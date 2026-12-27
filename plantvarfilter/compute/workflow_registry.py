"""
PlantOmicsGWAS Compute Engine - Workflow Registry

Central registry for Compute Engine workflow steps.

Design notes
------------
1. Workflow step IDs and output keys are intentionally different concepts.
2. Gene-PAV and variant-PAV are alternative PanGWAS inputs and must never
   overwrite the same output key.
3. The legacy step ID ``pav_matrix`` is retained for backward compatibility,
   but its output is explicitly named ``gene_pav_matrix``.
4. ``vcf_pav`` produces ``variant_pav_matrix``.
5. PanGWAS receives its matrix source explicitly through ``pav_source`` and
   either ``gene_pav_matrix`` or ``variant_pav_matrix``.
6. Gene-PAV and variant-PAV workflows are exposed separately.
7. VCF quality assessment can consume either a workflow-generated
   ``filtered_vcf`` or an externally supplied ``vcf``.
8. Variant-PAV construction can likewise consume either ``filtered_vcf``,
   an externally supplied ``vcf``, or a graph-derived ``graph_vcf``.
9. Conventional GWAS and genomic prediction consume an explicit PLINK
   BED/BIM/FAM prefix. VCF-to-PLINK conversion is represented by the
   dedicated ``vcf_to_plink`` workflow step.
10. ``vcf_to_plink`` can consume either workflow-generated ``filtered_vcf``
    or an externally supplied ``vcf``. It therefore has no unconditional
    bcftools-processing dependency, while predefined conventional workflows
    place it after VCF processing.
11. ``pangenome_graph`` constructs a pangenome graph from multiple genome
    assemblies.
12. ``graph_genotyping`` maps sequencing reads to a pangenome graph and
    produces a graph-derived multi-sample cohort VCF.
13. Graph construction, graph genotyping, variant-PAV construction, and
    PanGWAS are intentionally separate workflow stages.
14. ``graph_genotyping`` may consume either a graph produced by
    ``pangenome_graph`` or an externally supplied GFA/GBZ graph.
15. A pangenome graph must never be connected directly to variant-PAV
    construction because a graph is not a sample genotype matrix.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Set


class WorkflowRegistryError(ValueError):
    """Raised when a workflow definition is structurally invalid."""


@dataclass(frozen=True)
class WorkflowStep:
    step_id: str
    name: str
    module: str
    category: str
    description: str
    dependencies: List[str]
    required_inputs: List[str]
    optional_inputs: List[str]
    outputs: List[str]
    hpc_ready: bool = True
    enabled_by_default: bool = True


WORKFLOW_STEPS: Dict[str, WorkflowStep] = {
    # ------------------------------------------------------------------
    # Preprocessing
    # ------------------------------------------------------------------
    "reference_indexing": WorkflowStep(
        step_id="reference_indexing",
        name="Reference Genome Indexing",
        module="plantvarfilter.preanalysis.reference_manager",
        category="preprocessing",
        description="Prepare and index the reference genome.",
        dependencies=[],
        required_inputs=["reference_fasta"],
        optional_inputs=["index_prefix"],
        outputs=["reference_index", "indexed_reference_fasta", "bt2_prefix", "faidx"],
    ),

    "fastq_qc": WorkflowStep(
        step_id="fastq_qc",
        name="FASTQ Quality Control",
        module="plantvarfilter.preanalysis.fastq_qc",
        category="preprocessing",
        description="Perform quality control on raw FASTQ reads.",
        dependencies=[],
        required_inputs=["fastq_dir"],
        optional_inputs=["reads1", "reads2", "threads"],
        outputs=["qc_reports"],
    ),

    "alignment": WorkflowStep(
        step_id="alignment",
        name="Read Alignment",
        module="plantvarfilter.preanalysis.aligner",
        category="preprocessing",
        description="Align sequencing reads to the reference genome.",
        dependencies=["reference_indexing", "fastq_qc"],
        required_inputs=["fastq_dir", "reference_fasta"],
        optional_inputs=["reads1", "reads2", "platform", "threads"],
        outputs=["alignment_bam", "bam_file"],
    ),

    # ------------------------------------------------------------------
    # Variant processing
    # ------------------------------------------------------------------
    "bam_processing": WorkflowStep(
        step_id="bam_processing",
        name="BAM Processing",
        module="plantvarfilter.samtools_utils",
        category="variant_processing",
        description="Sort, fixmate, mark duplicates, index, and generate BAM statistics.",
        dependencies=["alignment"],
        required_inputs=["bam_file"],
        optional_inputs=["bam_dir", "threads", "remove_duplicates"],
        outputs=["final_bam", "final_bams", "bam_index", "bam_indexes"],
    ),

    "variant_calling": WorkflowStep(
        step_id="variant_calling",
        name="Variant Calling",
        module="plantvarfilter.variant_caller_utils",
        category="variant_processing",
        description="Call variants from one or more indexed BAM/CRAM alignment files.",
        dependencies=["bam_processing"],
        required_inputs=["reference_fasta"],
        optional_inputs=[
            "final_bam",
            "final_bams",
            "final_cram",
            "final_crams",
            "regions_bed",
            "min_baseq",
            "min_mapq",
            "ploidy",
            "threads",
        ],
        outputs=["raw_vcf"],
    ),

    "bcftools_processing": WorkflowStep(
        step_id="bcftools_processing",
        name="BCFtools Variant Processing",
        module="plantvarfilter.bcftools_utils",
        category="variant_processing",
        description=(
            "Normalize, sort, genotype-mask, filter, compress, index, "
            "and summarize VCF files."
        ),
        dependencies=["variant_calling"],
        required_inputs=["raw_vcf"],
        optional_inputs=[
            "reference_fasta",
            "regions_bed",
            "split_multiallelic",
            "filter_expr",
            "site_include_expr",
            "soft_filter_expr",
            "min_genotype_dp",
            "min_genotype_gq",
        ],
        outputs=["filtered_vcf"],
    ),

    # ------------------------------------------------------------------
    # Quality control
    # ------------------------------------------------------------------
    "vcf_quality": WorkflowStep(
        step_id="vcf_quality",
        name="VCF Quality Assessment",
        module="plantvarfilter.vcf_quality",
        category="quality_control",
        description=(
            "Assess VCF structure, genotype completeness, variant composition, "
            "and descriptive genotype-quality metrics using optional "
            "user-configured QC thresholds."
        ),
        dependencies=[],
        required_inputs=[],
        optional_inputs=[
            "filtered_vcf",
            "vcf",
            "max_sites_scan",
            "min_sites_required",
            "max_distribution_values",
            "random_seed",
            "max_site_missingness",
            "max_sample_missingness",
            "min_dp_median",
            "max_dp_median",
            "min_gq_median",
            "max_ab_deviation_mean",
            "max_multiallelic_ratio",
            "min_titv",
            "max_titv",
        ],
        outputs=[
            "quality_dir",
            "vcf_quality_report",
            "vcf_quality_json",
            "vcf_quality_distributions",
            "vcf_quality_score",
            "vcf_quality_verdict",
            "vcf_quality_data_type",
            "vcf_quality_assessment_basis",
        ],
    ),

    # ------------------------------------------------------------------
    # Genotype format conversion
    # ------------------------------------------------------------------
    "vcf_to_plink": WorkflowStep(
        step_id="vcf_to_plink",
        name="VCF to PLINK Conversion",
        module="plantvarfilter.gwas_pipeline",
        category="genotype_processing",
        description=(
            "Convert a normalized conventional VCF dataset to PLINK "
            "BED/BIM/FAM format for GWAS and genomic prediction."
        ),
        dependencies=[],
        required_inputs=[],
        optional_inputs=[
            "filtered_vcf",
            "vcf",
            "plink_keep_file",
            "keep_file",
            "sample_keep_file",
            "maf",
            "geno",
        ],
        outputs=[
            "plink_prefix",
            "plink_bed",
            "plink_bim",
            "plink_fam",
            "variant_map",
        ],
    ),

    # ------------------------------------------------------------------
    # Conventional association analysis / genomic prediction
    # ------------------------------------------------------------------
    "gwas": WorkflowStep(
        step_id="gwas",
        name="GWAS Analysis",
        module="plantvarfilter.gwas_pipeline",
        category="association_analysis",
        description=(
            "Run conventional genome-wide association analysis from an "
            "explicit PLINK BED/BIM/FAM genotype dataset."
        ),
        dependencies=[],
        required_inputs=["plink_prefix", "phenotype_file"],
        optional_inputs=[
            "bed_prefix",
            "phenotype",
            "pheno",
            "covariates_file",
            "covariates",
            "covar",
            "kinship_file",
            "method",
            "threads",
        ],
        outputs=[
            "gwas_dir",
            "gwas_results",
            "manhattan_plot",
            "qq_plot",
        ],
    ),

    "batch_gwas": WorkflowStep(
        step_id="batch_gwas",
        name="Batch GWAS",
        module="plantvarfilter.batch_gwas",
        category="association_analysis",
        description=(
            "Run conventional association analysis across multiple phenotype "
            "traits using an explicit PLINK BED/BIM/FAM genotype dataset."
        ),
        dependencies=[],
        required_inputs=["plink_prefix", "phenotype_file"],
        optional_inputs=[
            "bed_prefix",
            "phenotype",
            "pheno",
            "covariates_file",
            "covariates",
            "covar",
            "method",
            "threads",
            "trait_columns",
        ],
        outputs=["batch_gwas_dir"],
    ),

    "genomic_prediction": WorkflowStep(
        step_id="genomic_prediction",
        name="Genomic Prediction",
        module="plantvarfilter.genomic_prediction_pipeline",
        category="machine_learning",
        description=(
            "Run genomic prediction independently from GWAS using an explicit "
            "PLINK genotype dataset and phenotype data."
        ),
        dependencies=[],
        required_inputs=["plink_prefix", "phenotype_file"],
        optional_inputs=[
            "bed_prefix",
            "phenotype",
            "pheno",
            "algorithm",
            "test_size",
            "estimators",
            "model_nr",
            "max_depth",
            "threads",
        ],
        outputs=[
            "prediction_results",
            "model_metrics",
        ],
    ),

    "ld_analysis": WorkflowStep(
        step_id="ld_analysis",
        name="LD Analysis",
        module="plantvarfilter.ld_utils",
        category="association_analysis",
        description="Calculate LD decay, LD heatmap, and diversity metrics.",
        dependencies=["bcftools_processing"],
        required_inputs=["filtered_vcf"],
        optional_inputs=[
            "plink_prefix",
            "region",
            "window_kb",
            "window_snps",
            "min_r2",
        ],
        outputs=["ld_results"],
    ),

    # ------------------------------------------------------------------
    # Annotation / visualization
    # ------------------------------------------------------------------
    "annotation": WorkflowStep(
        step_id="annotation",
        name="GWAS Annotation",
        module="plantvarfilter.annotation_utils",
        category="annotation",
        description="Annotate conventional GWAS results with nearby genes.",
        dependencies=["gwas"],
        required_inputs=["gff_file", "gwas_results"],
        optional_inputs=[
            "window_kb",
            "chr_col",
            "pos_col",
            "region",
            "variant_map",
            "variant_map_path",
        ],
        outputs=["annotated_gwas"],
    ),

    "plots": WorkflowStep(
        step_id="plots",
        name="Pipeline Visualization",
        module="plantvarfilter.pipeline_plots",
        category="visualization",
        description="Generate optional phenotype and genotype summary visualizations.",
        dependencies=[],
        required_inputs=[],
        optional_inputs=["plink_prefix", "phenotype_file"],
        outputs=["plots"],
        enabled_by_default=False,
    ),

    # ------------------------------------------------------------------
    # Pangenome graph construction / graph genotyping
    # ------------------------------------------------------------------
    "pangenome_graph": WorkflowStep(
        step_id="pangenome_graph",
        name="Pangenome Graph Construction",
        module="plantvarfilter.pangenome_builder",
        category="pangenome",
        description=(
            "Construct a pangenome graph from multiple genome assemblies "
            "using minigraph and prepare graph representations for downstream "
            "graph-aware analysis."
        ),
        dependencies=[],
        required_inputs=["assemblies_input"],
        optional_inputs=[
            "output_dir",
            "mode",
            "subset_n",
            "threads",
            "minigraph_preset",
            "backbone_strategy",
            "backbone",
            "vg_gzip_only",
        ],
        outputs=[
            "pangenome_dir",
            "pangenome_gfa",
            "pangenome_vg",
            "pangenome_vg_gz",
            "pangenome_manifest",
            "pangenome_report",
            "pangenome_log",
        ],
    ),

    "graph_genotyping": WorkflowStep(
        step_id="graph_genotyping",
        name="Pangenome Graph Genotyping",
        module="plantvarfilter.pangenome_module.graph_genotyping",
        category="pangenome",
        description=(
            "Map short-read sequencing samples to a pangenome graph and "
            "produce a graph-derived multi-sample cohort VCF for downstream "
            "variant-PAV or genotype-based analysis."
        ),
        dependencies=[],
        required_inputs=[],
        optional_inputs=[
            "graph_path",
            "pangenome_gfa",
            "mapping_graph",
            "graph_samples",
            "sample_manifest",
            "reference_paths",
            "threads",
            "min_mapq",
            "min_base_quality",
            "ploidy",
            "keep_raw_gam",
            "keep_raw_vcf",
        ],
        outputs=[
            "graph_genotyping_dir",
            "graph_mapping_graph",
            "graph_sites_vcf",
            "graph_vcf",
            "graph_vcf_index",
            "graph_genotyping_manifest",
            "graph_genotyping_report",
            "graph_genotyping_log",
        ],
    ),

    # ------------------------------------------------------------------
    # PAV / PanGWAS
    # ------------------------------------------------------------------
    "pav_matrix": WorkflowStep(
        step_id="pav_matrix",
        name="Gene PAV Matrix Construction",
        module="plantvarfilter.pangenome_module.pav_matrix_builder",
        category="pangenome",
        description=(
            "Build a gene presence/absence and copy-number matrix from "
            "OrthoFinder orthogroups (recommended), or from per-sample "
            "GFF/GTF files when all annotations share one gene-ID space."
        ),
        dependencies=[],
        required_inputs=[],
        optional_inputs=[
            "orthogroups_file",
            "orthogroups_unassigned_file",
            "orthogroup_sample_map",
            "soft_core_fraction",
            "gff_dir",
            "pav_input",
            "sample_list",
            "gene_id_field",
            "max_genes",
            "sort_genes",
        ],
        outputs=[
            "pangenome_dir",
            "gene_pav_matrix",
            "gene_copy_number",
            "gene_pav_annotation",
            "gene_pav_origin",
        ],
    ),

    "vcf_pav": WorkflowStep(
        step_id="vcf_pav",
        name="Variant PAV Matrix Construction",
        module="plantvarfilter.pangenome_module.vcf_pav_builder",
        category="pangenome",
        description=(
            "Build an allele-level variant matrix (one column per ALT "
            "allele, SNP/indel/SV classified) from a graph-derived or "
            "linear-reference multi-sample VCF, preserving missing genotypes."
        ),
        dependencies=[],
        required_inputs=[],
        optional_inputs=[
            "filtered_vcf",
            "vcf",
            "graph_vcf",
            "max_variants",
            "variant_encoding",
            "sv_min_length",
        ],
        outputs=[
            "pangenome_dir",
            "variant_pav_matrix",
            "variant_pav_annotation",
            "variant_pav_origin",
            "variant_encoding",
        ],
    ),

    "pangwas": WorkflowStep(
        step_id="pangwas",
        name="Pan-GWAS Analysis",
        module="plantvarfilter.pangenome_module.pangwas_pipeline",
        category="pangenome",
        description=(
            "Run PanGWAS on one explicitly selected marker source: gene "
            "PAV, variant alleles (with joint multi-allelic site tests), or "
            "joint SNP + SV + gene-PAV with SNP-based kinship."
        ),
        dependencies=[],
        required_inputs=["phenotype_file"],
        optional_inputs=[
            "phenotype",
            "pav_source",
            "gene_pav_matrix",
            "variant_pav_matrix",
            "pav_matrix",
            "trait",
            "category",
            "method",
            "covariates_file",
            "kinship_file",
            "max_marker_missingness",
            "min_presence_count",
            "min_absence_count",
            "case_value",
            "alpha",
            "reml_log_delta_min",
            "reml_log_delta_max",
            "logistic_max_iter",
            "logistic_tolerance",
            "logistic_firth",
            "loco",
            "lmm_missing",
            "site_tests",
            "variant_pav_annotation",
            "variant_pav_origin",
            "gene_pav_origin",
            "joint_method",
        ],
        outputs=[
            "pangenome_dir",
            "pangwas_results",
            "pangwas_source",
            "pangwas_site_results",
            "pangwas_joint_summary",
            "pangwas_provenance",
        ],
    ),

    "pangwas_plots": WorkflowStep(
        step_id="pangwas_plots",
        name="Pan-GWAS Plots",
        module="plantvarfilter.pangenome_module.pangwas_plots",
        category="visualization",
        description="Generate Manhattan-style visualization for PanGWAS results.",
        dependencies=["pangwas"],
        required_inputs=["pangwas_results"],
        optional_inputs=[
            "p_col",
            "marker_col",
            "alpha",
        ],
        outputs=["pangwas_manhattan"],
    ),
}


# ----------------------------------------------------------------------
# Workflow definitions
# ----------------------------------------------------------------------

DEFAULT_HPC_WORKFLOW: List[str] = [
    "reference_indexing",
    "fastq_qc",
    "alignment",
    "bam_processing",
    "variant_calling",
    "bcftools_processing",
    "vcf_quality",
    "vcf_to_plink",
    "gwas",
    "annotation",
    "batch_gwas",
    "genomic_prediction",
    "ld_analysis",
]


PANGENOME_GENE_WORKFLOW: List[str] = [
    "pav_matrix",
    "pangwas",
    "pangwas_plots",
]


PANGENOME_VARIANT_WORKFLOW: List[str] = [
    "vcf_pav",
    "pangwas",
    "pangwas_plots",
]


PANGENOME_GRAPH_WORKFLOW: List[str] = [
    "pangenome_graph",
    "graph_genotyping",
    "vcf_pav",
    "pangwas",
    "pangwas_plots",
]


# Backward-compatible pangenome alias.
PANGENOME_WORKFLOW: List[str] = PANGENOME_VARIANT_WORKFLOW.copy()


FULL_GENE_WORKFLOW: List[str] = DEFAULT_HPC_WORKFLOW + [
    "pav_matrix",
    "pangwas",
    "pangwas_plots",
]


FULL_VARIANT_WORKFLOW: List[str] = DEFAULT_HPC_WORKFLOW + [
    "vcf_pav",
    "pangwas",
    "pangwas_plots",
]


# The graph workflow is intentionally independent from DEFAULT_HPC_WORKFLOW.
# Conventional linear-reference alignment/calling and graph-based
# alignment/genotyping are separate upstream genotype-generation routes.
FULL_GRAPH_WORKFLOW: List[str] = PANGENOME_GRAPH_WORKFLOW.copy()


# Backward-compatible full alias.
FULL_WORKFLOW: List[str] = FULL_VARIANT_WORKFLOW.copy()


# ----------------------------------------------------------------------
# Registry access
# ----------------------------------------------------------------------

def get_step(step_id: str) -> WorkflowStep:
    """Return one registered workflow step."""

    if step_id not in WORKFLOW_STEPS:
        available = ", ".join(sorted(WORKFLOW_STEPS))
        raise KeyError(
            f"Unknown workflow step: {step_id}. "
            f"Available steps: {available}"
        )

    return WORKFLOW_STEPS[step_id]


def list_steps(
    category: Optional[str] = None,
    enabled_only: bool = False,
    hpc_only: bool = False,
) -> List[WorkflowStep]:
    """List registered workflow steps."""

    steps = list(WORKFLOW_STEPS.values())

    if category:
        steps = [step for step in steps if step.category == category]

    if enabled_only:
        steps = [step for step in steps if step.enabled_by_default]

    if hpc_only:
        steps = [step for step in steps if step.hpc_ready]

    return steps


def get_workflow(workflow_name: str = "full") -> List[WorkflowStep]:
    """
    Return a predefined workflow.

    Supported names
    ---------------
    default
        Conventional linear-reference workflow.

    pangenome
        Backward-compatible alias for pangenome_variant.

    pangenome_variant
        Existing/external/conventional multi-sample VCF -> variant-PAV ->
        PanGWAS.

    variant_pangenome
        Alias for pangenome_variant.

    pangenome_gene
        GFF/GTF-derived gene-PAV -> PanGWAS.

    gene_pangenome
        Alias for pangenome_gene.

    pangenome_graph
        Assemblies -> pangenome graph -> graph genotyping -> graph-derived
        multi-sample VCF -> variant-PAV -> PanGWAS.

    graph_pangenome
        Alias for pangenome_graph.

    full
        Backward-compatible alias for full_variant.

    full_variant
        Conventional workflow + variant-PAV PanGWAS.

    full_gene
        Conventional workflow + gene-PAV PanGWAS.

    full_graph
        Graph construction/genotyping + variant-PAV PanGWAS.
    """

    name = str(workflow_name).strip().lower()

    workflow_map: Dict[str, List[str]] = {
        "default": DEFAULT_HPC_WORKFLOW,

        "pangenome": PANGENOME_WORKFLOW,
        "pangenome_variant": PANGENOME_VARIANT_WORKFLOW,
        "variant_pangenome": PANGENOME_VARIANT_WORKFLOW,

        "pangenome_gene": PANGENOME_GENE_WORKFLOW,
        "gene_pangenome": PANGENOME_GENE_WORKFLOW,

        "pangenome_graph": PANGENOME_GRAPH_WORKFLOW,
        "graph_pangenome": PANGENOME_GRAPH_WORKFLOW,

        "full": FULL_WORKFLOW,
        "full_variant": FULL_VARIANT_WORKFLOW,
        "full_gene": FULL_GENE_WORKFLOW,
        "full_graph": FULL_GRAPH_WORKFLOW,
    }

    if name not in workflow_map:
        allowed = ", ".join(sorted(workflow_map))
        raise ValueError(
            f"Unknown workflow: {workflow_name}. "
            f"Available workflows: {allowed}"
        )

    step_ids = workflow_map[name]
    validate_workflow(step_ids)

    return [get_step(step_id) for step_id in step_ids]


# ----------------------------------------------------------------------
# Registry validation
# ----------------------------------------------------------------------

def _validate_registry() -> None:
    """
    Validate structural properties of WORKFLOW_STEPS itself.

    Checks:
    - dictionary key matches WorkflowStep.step_id
    - dependencies refer to known steps
    - duplicate output keys within one step
    - duplicate input keys within one step
    - required/optional input overlap
    """

    for registry_key, step in WORKFLOW_STEPS.items():
        if registry_key != step.step_id:
            raise WorkflowRegistryError(
                f"Registry key '{registry_key}' does not match "
                f"WorkflowStep.step_id '{step.step_id}'."
            )

        for dependency in step.dependencies:
            if dependency not in WORKFLOW_STEPS:
                raise WorkflowRegistryError(
                    f"Step '{step.step_id}' depends on unknown step "
                    f"'{dependency}'."
                )

        if len(step.outputs) != len(set(step.outputs)):
            raise WorkflowRegistryError(
                f"Step '{step.step_id}' contains duplicate output keys."
            )

        if len(step.required_inputs) != len(set(step.required_inputs)):
            raise WorkflowRegistryError(
                f"Step '{step.step_id}' contains duplicate required inputs."
            )

        if len(step.optional_inputs) != len(set(step.optional_inputs)):
            raise WorkflowRegistryError(
                f"Step '{step.step_id}' contains duplicate optional inputs."
            )

        overlap = set(step.required_inputs) & set(step.optional_inputs)

        if overlap:
            raise WorkflowRegistryError(
                f"Step '{step.step_id}' defines input(s) as both required "
                f"and optional: {sorted(overlap)}"
            )


def _validate_no_duplicate_steps(step_ids: Sequence[str]) -> None:
    """Reject duplicate step IDs within one workflow."""

    seen: Set[str] = set()
    duplicates: Set[str] = set()

    for step_id in step_ids:
        if step_id in seen:
            duplicates.add(step_id)

        seen.add(step_id)

    if duplicates:
        raise WorkflowRegistryError(
            "Workflow contains duplicate step IDs: "
            + ", ".join(sorted(duplicates))
        )


def _validate_dependency_order(step_ids: Sequence[str]) -> None:
    """
    Ensure explicit dependencies appear before dependent steps.

    Steps whose producers can be supplied externally intentionally have no
    unconditional producer dependency. Runtime validation is responsible for
    verifying that accepted inputs are actually available.
    """

    positions = {
        step_id: index
        for index, step_id in enumerate(step_ids)
    }

    for step_id in step_ids:
        step = get_step(step_id)

        for dependency in step.dependencies:
            if dependency not in positions:
                raise WorkflowRegistryError(
                    f"Workflow contains '{step_id}' but is missing its "
                    f"dependency '{dependency}'."
                )

            if positions[dependency] >= positions[step_id]:
                raise WorkflowRegistryError(
                    f"Dependency order is invalid: '{dependency}' must appear "
                    f"before '{step_id}'."
                )


def _validate_plink_routes(step_ids: Sequence[str]) -> None:
    """
    Validate ordering of the optional VCF-to-PLINK producer.

    GWAS, batch GWAS, and genomic prediction may consume an externally supplied
    plink_prefix, so vcf_to_plink is not mandatory in every custom workflow.

    If vcf_to_plink is present together with a PLINK-consuming step, however,
    it must appear before that consumer.
    """

    if "vcf_to_plink" not in step_ids:
        return

    producer_pos = step_ids.index("vcf_to_plink")

    for consumer in ("gwas", "batch_gwas", "genomic_prediction"):
        if consumer in step_ids and producer_pos >= step_ids.index(consumer):
            raise WorkflowRegistryError(
                f"'vcf_to_plink' must run before '{consumer}' when both "
                "steps are present in the same workflow."
            )


def _validate_pangwas_route(step_ids: Sequence[str]) -> None:
    """
    Validate PanGWAS producer ordering.

    A workflow may contain pav_matrix (gene PAV), vcf_pav (variant alleles)
    or both. With both, PanGWAS needs an explicit pangenome.pav_source
    ('gene', 'variant' or 'joint'); the PanGWAS step enforces this at run
    time so that matrix provenance is never ambiguous. A custom workflow may
    omit both when externally generated matrices are supplied.
    """

    if "pangwas" not in step_ids:
        return

    has_gene = "pav_matrix" in step_ids
    has_variant = "vcf_pav" in step_ids

    if not has_gene and not has_variant:
        return

    pangwas_pos = step_ids.index("pangwas")

    if has_gene and step_ids.index("pav_matrix") >= pangwas_pos:
        raise WorkflowRegistryError(
            "'pav_matrix' must run before 'pangwas'."
        )

    if has_variant and step_ids.index("vcf_pav") >= pangwas_pos:
        raise WorkflowRegistryError(
            "'vcf_pav' must run before 'pangwas'."
        )


def _validate_graph_route(step_ids: Sequence[str]) -> None:
    """
    Validate graph construction/genotyping/PAV ordering.

    Graph construction, graph genotyping, and variant-PAV construction are
    independent stages. Each stage may also consume externally supplied input,
    so none of the producer steps is universally mandatory.

    When multiple graph stages are included together, however, their order
    must be biologically and computationally valid.
    """

    positions = {
        step_id: index
        for index, step_id in enumerate(step_ids)
    }

    ordered_pairs = [
        ("pangenome_graph", "graph_genotyping"),
        ("graph_genotyping", "vcf_pav"),
        ("vcf_pav", "pangwas"),
    ]

    for producer, consumer in ordered_pairs:
        if producer in positions and consumer in positions:
            if positions[producer] >= positions[consumer]:
                raise WorkflowRegistryError(
                    f"Invalid graph workflow order: '{producer}' must run "
                    f"before '{consumer}'."
                )

    if "pangenome_graph" in positions and "vcf_pav" in positions:
        if "graph_genotyping" not in positions:
            raise WorkflowRegistryError(
                "A workflow cannot connect 'pangenome_graph' directly to "
                "'vcf_pav'. Graph construction does not produce sample "
                "genotypes. Insert 'graph_genotyping' between them."
            )

    if "pangenome_graph" in positions and "pangwas" in positions:
        if "graph_genotyping" not in positions:
            raise WorkflowRegistryError(
                "A pangenome graph cannot be used directly for PanGWAS. "
                "Insert 'graph_genotyping' to generate sample-level graph "
                "genotypes before association analysis."
            )

    if "graph_genotyping" in positions and "pangwas" in positions:
        if "vcf_pav" not in positions:
            raise WorkflowRegistryError(
                "The current graph-to-PanGWAS route requires 'vcf_pav' "
                "between 'graph_genotyping' and 'pangwas'."
            )


def _validate_output_collisions(step_ids: Sequence[str]) -> None:
    """
    Detect unsafe duplicate output keys inside one workflow.

    Some generic metadata outputs are intentionally shared and therefore
    allowed. Data products that would silently overwrite each other are
    rejected.
    """

    allowed_shared_outputs = {
        "pangenome_dir",
    }

    producers: Dict[str, List[str]] = {}

    for step_id in step_ids:
        step = get_step(step_id)

        for output in step.outputs:
            producers.setdefault(output, []).append(step_id)

    collisions = {
        output: steps
        for output, steps in producers.items()
        if len(steps) > 1 and output not in allowed_shared_outputs
    }

    if collisions:
        details = "; ".join(
            f"{output}: {', '.join(steps)}"
            for output, steps in sorted(collisions.items())
        )

        raise WorkflowRegistryError(
            f"Workflow contains output-key collisions: {details}"
        )


def validate_workflow(step_ids: List[str]) -> bool:
    """
    Validate a workflow definition.

    Validation includes:
    - all step IDs exist
    - no duplicate steps
    - explicit dependency availability/order
    - VCF-to-PLINK ordering when the converter is present
    - no ambiguous gene/variant PanGWAS source
    - valid graph construction/genotyping/PAV ordering
    - no unsafe output-key collisions
    """

    if not isinstance(step_ids, list):
        raise TypeError(
            "step_ids must be a list of workflow step IDs."
        )

    if not step_ids:
        raise WorkflowRegistryError(
            "Workflow cannot be empty."
        )

    for step_id in step_ids:
        get_step(step_id)

    _validate_no_duplicate_steps(step_ids)
    _validate_dependency_order(step_ids)
    _validate_plink_routes(step_ids)
    _validate_pangwas_route(step_ids)
    _validate_graph_route(step_ids)
    _validate_output_collisions(step_ids)

    return True


# Validate the static registry at import time.
_validate_registry()


__all__ = [
    "WorkflowRegistryError",
    "WorkflowStep",
    "WORKFLOW_STEPS",
    "DEFAULT_HPC_WORKFLOW",
    "PANGENOME_GENE_WORKFLOW",
    "PANGENOME_VARIANT_WORKFLOW",
    "PANGENOME_GRAPH_WORKFLOW",
    "PANGENOME_WORKFLOW",
    "FULL_GENE_WORKFLOW",
    "FULL_VARIANT_WORKFLOW",
    "FULL_GRAPH_WORKFLOW",
    "FULL_WORKFLOW",
    "get_step",
    "list_steps",
    "get_workflow",
    "validate_workflow",
]