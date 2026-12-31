# Configuration file reference

The configuration file (`config.yaml`) describes a whole study for the
Compute Engine. This page lists every section and setting. For a gentle
introduction, read [HPC and Compute Engine](../guide/hpc.md) first; for a
working example, see the [Quick start](../quickstart.md).

!!! tip "How to write the file"
    - It is a plain text file. Edit it with any text editor (not Word).
    - Each setting is `name: value`. Settings that belong to a section are
      indented with **spaces** (two is usual), never tabs.
    - Text after `#` is a comment and is ignored.
    - Paths can be relative to the folder you run the command from.
    - You only need the sections and settings you use. Anything left out takes its default.

## Overview

| Section | What it holds |
|---|---|
| [`project`](#project) | A name and description for the study |
| [`input`](#input) | Where your files are |
| [`output`](#output) | Where results are written |
| [`compute`](#compute) | Cores, memory and resume |
| [`steps`](#steps) | Which steps to run |
| Step sections | Settings of single steps, e.g. [`gwas`](#gwas), [`pangenome`](#pangenome) |
| [`hpc`](#hpc) | Cluster job settings (only for `submit` and `write-job`) |

---

## project

```yaml
project:
  name: wheat_panel_2026
  description: Flowering time GWAS, 2026 trial
```

For your own record; used in job names and reports.

## input

Your input files. Give only the ones your steps need; a step that produces a
file passes it to the next step automatically.

| Setting | File | Also accepted as |
|---|---|---|
| `reference_fasta` | Reference genome (FASTA) | `reference`, `genome` |
| `fastq_dir` | Folder with reads named `<sample>_R1` / `<sample>_R2` | `reads_dir`, `raw_reads` |
| `samples_file` | Instead of `fastq_dir`: a table with columns `sample`, `reads1`, `reads2` | |
| `reads1`, `reads2` | The reads of a single sample | `r1`, `r2` |
| `bam_file` | An existing alignment, to start after alignment | `bam`, `final_bam` |
| `raw_vcf` | An existing VCF, to start at VCF cleaning | `vcf` |
| `filtered_vcf` | An already cleaned VCF, to start at PLINK conversion | `vcf` |
| `plink_prefix` | Existing PLINK files (shared name), to start at GWAS | `bed_prefix` |
| `phenotype_file` | Phenotype table ([format](../guide/gwas.md#the-phenotype-table)) | `phenotype`, `pheno` |
| `covariates_file` | Covariate table | `covar` |
| `gff_file` | Gene annotation (GFF3 or GTF) | `gtf_file`, `annotation_file` |
| `gwas_results` | An existing GWAS results table, for annotation only | `gwas_file` |
| **Pangenome** | | |
| `assemblies_input` | Folder of genome assemblies (graph construction) | |
| `graph_path` | An existing pangenome graph (GFA, VG or GBZ) | |
| `graph_samples` | Sample table for graph genotyping (`sample_id`, `read1`, `read2`) | `sample_manifest` |
| `reference_paths` | Name(s) of the backbone path in the graph | |
| `graph_vcf` | A graph-derived VCF, to start at pangenome association | |
| `orthogroups_file` | OrthoFinder `Orthogroups.tsv` or `Orthogroups.GeneCount.tsv` | |
| `orthogroups_unassigned_file` | OrthoFinder `Orthogroups_UnassignedGenes.tsv` | |
| `orthogroup_sample_map` | Two columns: OrthoFinder accession name, sample name (when they differ) | |

## output

```yaml
output:
  dir: results
```

| Setting | Meaning |
|---|---|
| `dir` | The folder for all results. Each step writes to its own subfolder ([Output files](outputs.md)). |

## compute

```yaml
compute:
  threads: 8
  memory: 32G
  resume: true
```

| Setting | Default | Meaning |
|---|---|---|
| `threads` | `1` | Processor cores the steps may use |
| `memory` | | Memory available to the study (e.g. `32G`). On a cluster, match `hpc.memory`. |
| `resume` | `false` | `true`: when you run again, steps that finished successfully are skipped |
| `overwrite` | `false` | `true`: allow existing result files to be replaced |

## steps

Set a step to `true` to run it. Steps always run in this order, and each uses
the outputs of the steps before it. Type `plantomicsgwas-compute list-steps`
to see the list in the terminal.

| Step | What it does | Explained in |
|---|---|---|
| `reference_indexing` | Index the reference genome | [Reads to VCF](../guide/reads-to-vcf.md) |
| `fastq_qc` | Read quality reports | [Reads to VCF](../guide/reads-to-vcf.md) |
| `alignment` | Align reads | [Reads to VCF](../guide/reads-to-vcf.md) |
| `bam_processing` | Sort, mark duplicates, coverage statistics | [Reads to VCF](../guide/reads-to-vcf.md) |
| `variant_calling` | Call variants in all samples together | [Reads to VCF](../guide/reads-to-vcf.md) |
| `bcftools_processing` | Clean the VCF | [VCF quality control](../guide/vcf-qc.md) |
| `vcf_quality` | VCF quality report | [VCF quality control](../guide/vcf-qc.md) |
| `vcf_to_plink` | Convert to PLINK | [VCF quality control](../guide/vcf-qc.md) |
| `gwas` | GWAS for one trait | [GWAS](../guide/gwas.md) |
| `batch_gwas` | GWAS for every trait in the table | [GWAS](../guide/gwas.md) |
| `genomic_prediction` | Genomic prediction | [Genomic prediction](../guide/prediction.md) |
| `ld_analysis` | LD decay, heatmap and diversity | [Loci and candidate genes](../guide/loci-genes.md) |
| `annotation` | Nearest gene for every GWAS marker | [Loci and candidate genes](../guide/loci-genes.md) |
| `plots` | Summary plots of the workflow | |
| `pangenome_graph` | Build a pangenome graph | [Pangenome](../guide/pangenome.md) |
| `graph_genotyping` | Genotype the panel on the graph | [Pangenome](../guide/pangenome.md) |
| `pav_matrix` | Gene presence/absence from orthogroups | [Pangenome](../guide/pangenome.md) |
| `vcf_pav` | Allele-level markers from a (graph) VCF | [Pangenome](../guide/pangenome.md) |
| `pangwas` | Pangenome association | [Pangenome](../guide/pangenome.md) |
| `pangwas_plots` | Pangenome Manhattan plot | [Pangenome](../guide/pangenome.md) |

---

## Step settings

Every setting below is optional. The defaults match the command-line defaults.

### fastq_qc

| Setting | Default | Meaning |
|---|---|---|
| `platform` | `illumina` | `illumina`, `ont`, `pacbio` or `hifi` |
| `sample_max` | | Number of reads sampled for statistics |

### alignment

| Setting | Default | Meaning |
|---|---|---|
| `platform` | `illumina` | Short reads use Bowtie2; `ont`, `pacbio`, `hifi` use Minimap2 |
| `read_group` | sample name | Read-group text added to the alignments |

### bam_processing

| Setting | Default | Meaning |
|---|---|---|
| `remove_duplicates` | `false` | Delete duplicates instead of marking them |
| `compute_bam_stats` | `true` | Coverage statistics |
| `keep_temps` | `false` | Keep intermediate files |

### variant_calling

| Setting | Default | Meaning |
|---|---|---|
| `ploidy` | `2` | Ploidy for genotype calling |
| `min_mapq` | `20` | Minimum mapping quality of reads |
| `min_baseq` | `13` | Minimum base quality |
| `regions_bed` | whole genome | BED file of regions to call |

### bcftools_processing

| Setting | Default | Meaning |
|---|---|---|
| `filter_expr` | | Site filter, e.g. `"QUAL>=30"` or `"QUAL>=30 && INFO/DP>=10"` |
| `min_genotype_dp` | | Genotypes with fewer reads become missing (e.g. `5`) |
| `min_genotype_gq` | | Genotypes with lower quality become missing (e.g. `20`) |
| `split_multiallelic` | `true` | One record per alternative allele |
| `left_align` | `true` | Align indels consistently (needs `reference_fasta`) |
| `sort_vcf` | `true` | Sort the output |
| `set_id_from_fields` | `true` | Give every variant an ID |
| `remove_filtered` | `false` | Remove sites not marked PASS |
| `fill_tags` | `false` | Add allele count and frequency tags |

### vcf_quality

| Setting | Default | Meaning |
|---|---|---|
| `max_sites_scan` | `200000` | Sites sampled for the report |
| `min_sites_required` | `5000` | Minimum sites for a full report |
| `random_seed` | `42` | Makes the sampling repeatable |

### vcf_to_plink

| Setting | Default | Meaning |
|---|---|---|
| `maf` | `0.05` | Minimum minor allele frequency |
| `geno` | `0.10` | Maximum share of missing genotypes per marker |

### gwas

| Setting | Default | Meaning |
|---|---|---|
| `method` | `FaST-LMM` | `FaST-LMM`, `FarmCPU`, `GLM-PLINK2`, `Linear regression`, `SAIGE`, `RandomForest`, `XGBoost`, `Ridge` |
| `kinship_method` | `vanraden` | `vanraden` or `loco` |
| `kinship_file` | | A kinship matrix computed beforehand |

The phenotype and covariates come from `input`.

### genomic_prediction

| Setting | Default | Meaning |
|---|---|---|
| `algorithm` (or `model`) | `GBLUP` | `GBLUP`, `LMM`, `Ridge`, `RandomForest`, `XGBoost` |
| `test_size` | `0.3` | Share hidden in each fold (`0.2` = 5 folds) |
| `model_nr` | `5` | Repeats of the cross-validation |
| `estimators` | `100` | Trees (RandomForest, XGBoost) |
| `max_depth` | `3` | Tree depth (XGBoost) |

### ld

| Setting | Default | Meaning |
|---|---|---|
| `do_decay`, `do_heatmap`, `do_diversity` | `true` | Which LD analyses to run |
| `window_kb` | `500` | Window for LD pairs (kb) |
| `window_snps` | `5000` | Maximum markers apart for LD pairs |
| `max_dist_kb` | `1000` | Largest distance in the decay plot |
| `min_r2` | `0.1` | Smallest r² reported |
| `region` | | Region for the heatmap, e.g. `5:1000000-2000000` |
| `max_snps_for_plot` | `500` | Markers shown in the heatmap |
| `keep_samples` | | File listing the samples to use |

### annotation

| Setting | Default | Meaning |
|---|---|---|
| `window_kb` | `50` | Distance within which the nearest gene is reported |

### pangenome

Settings of all pangenome steps. Explained in
[Pangenome association](../guide/pangenome.md#settings-you-may-want-to-change).

| Setting | Default | Meaning |
|---|---|---|
| `pav_source` | | `joint` (all marker types, recommended), `variant` or `gene` |
| `trait` | | Phenotype column to analyse |
| `variant_encoding` | `allele` | `allele` (one marker per allele), `dosage` or `site` |
| `sv_min_length` | `50` | Length change (bp) from which a variant is an SV |
| `variant_min_dp` | `5` | Genotypes with fewer reads become missing |
| `variant_min_gq` | `20` | Genotypes with lower quality become missing |
| `min_presence_count` | `5` | Minimum accessions carrying a marker |
| `min_absence_count` | `5` | Minimum accessions lacking a marker |
| `max_marker_missingness` | `0.20` | Maximum share of missing genotypes per marker |
| `site_tests` | `true` | Also test all alleles of a site together |
| `loco` | on | Leave-one-chromosome-out kinship |
| `joint_method` | `lmm` | `lmm`, `ols` or `logistic` |
| `joint_kinship_layer` | `SNP` | Marker type used for the kinship |
| `joint_include_gene_pav` | `true` | Include gene PAV in the joint model when available |
| `covariates_file`, `kinship_file` | | Covariates; a kinship matrix computed beforehand |
| `alpha` | `0.05` | Significance level for the multiple-testing corrections |
| `soft_core_fraction` | `0.95` | Orthogroups present in at least this share of accessions are treated as (soft-)core |

---

## hpc

Used only by `plantomicsgwas-compute submit` and `write-job`. Explained in
[HPC and Compute Engine](../guide/hpc.md#2-add-an-hpc-section).

| Setting | Meaning |
|---|---|
| `scheduler` | `slurm`, `pbs` or `lsf` |
| `job_name` | Name shown in the queue |
| `partition` | Queue name of your cluster |
| `account` | Project/account name, if your cluster uses one |
| `nodes`, `tasks_per_node`, `cpus_per_task` | Resources requested. Keep `cpus_per_task` equal to `compute.threads`. |
| `memory` | Memory requested, e.g. `64G` |
| `time` | Maximum run time, e.g. `"24:00:00"` |
| `conda_env` | Conda environment to switch on in the job |
| `container` | Path to an Apptainer/Singularity image (used instead of `conda_env`) |
| `container_runtime` | `apptainer` (default) or `singularity` |
| `container_bind` | Extra folders the container may see, e.g. `[/scratch]` |
| `email`, `mail_type` | E-mail notifications, e.g. `END,FAIL` |
| `array` | `true` to run one cluster task per trait, chromosome or sample |
| `array_mode` | `traits`, `chromosomes` or `samples` |
| `chunk_size` | Items per array task |
| `chromosomes`, `samples` | The lists used by those array modes |