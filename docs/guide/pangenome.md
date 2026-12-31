# Pangenome association

A standard GWAS compares every accession to **one** reference genome. Anything
the reference does not have is invisible: genes that are present in some
accessions and absent in others, large insertions and deletions, and other
structural variants (SVs). Many important crop traits are caused by exactly
these variants.

A **pangenome** combines the genomes of many accessions, so these variants can
be seen and tested. This page explains how PlantOmicsGWAS tests them for
association with a trait.

## What the pangenome route adds

| Standard GWAS | Pangenome association |
|---|---|
| SNPs and small indels against one reference | SNPs, indels **and structural variants** from a graph of many genomes |
| A site with three or more alleles is split into separate yes/no records | **Every allele** of a site is its own marker, and all alleles of a site can be **tested together** |
| Genes missing from the reference cannot be tested | **Gene presence/absence (PAV)**: whether each gene family is present in each accession |
| | All marker types in **one model**, with the same samples, covariates and relatedness correction, so their results can be compared directly |

## The route at a glance

```mermaid
flowchart LR
    subgraph G ["1 · Build (optional)"]
        AS[Genome assemblies] --> GR[Pangenome graph<br>minigraph]
    end
    subgraph T ["2 · Genotype (optional)"]
        R[Short reads of<br>each accession] --> V[Graph genotyping<br>vg]
    end
    GR --> V
    V --> VCF[(Graph-derived VCF)]
    X[(VCF made elsewhere)] -.-> VCF
    subgraph A ["3 · Analyse"]
        VCF --> AL[Allele-level markers<br>SNP · indel · SV]
        OG[OrthoFinder<br>orthogroups] --> PAV[Gene presence/absence]
        AL --> J[Joint mixed model]
        PAV --> J
        PH[Phenotype] --> J
    end
    J --> RES[(Results per marker<br>and per site)]
```

**You can start at any of the three stages.** Many groups already have a
graph or a graph-derived VCF from a pangenome project; then only stage 3 is needed.

| You have | Start at |
|---|---|
| Genome assemblies of several accessions, and reads of your panel | Stage 1 |
| A pangenome graph (GFA, VG or GBZ) and reads of your panel | Stage 2 |
| A VCF from graph genotyping (e.g. from vg, PanGenie or a published panel) | Stage 3 |
| OrthoFinder results for your assemblies | Stage 3, gene presence/absence |

!!! info "How to run the pangenome route"
    The analysis (stage 3) runs from a **configuration file** with the Compute
    Engine, or from the **graphical interface**. Stages 1 and 2 are also
    available as single commands (`pangenome` and `graph-genotype`).

---

## Stage 1 · Build a pangenome graph (optional)

Put the genome assemblies (FASTA files, one per accession) in one folder:

```bash
plantomicsgwas pangenome --assemblies assemblies/ --out graph/ --threads 16
```

PlantOmicsGWAS runs **minigraph** for you. One assembly is used as the
backbone (its coordinates are used in the VCF later); by default the largest.

| Option | Use it when |
|---|---|
| `--backbone ref.fa` | You want a specific assembly (usually your reference genome) as backbone. **Recommended**, so positions match your annotation. |
| `--mode fast --subset-n 25` | You have many assemblies and want a quick graph from a subset |
| `--backbone-strategy first` | Use the first assembly instead of the largest as backbone |

## Stage 2 · Genotype your panel on the graph (optional)

Each accession's short reads are aligned to the graph and genotyped at every
variable site with **vg**. First make a sample table (tab-separated):

```text
sample_id    read1                    read2
Acc001       reads/Acc001_R1.fq.gz    reads/Acc001_R2.fq.gz
Acc002       reads/Acc002_R1.fq.gz    reads/Acc002_R2.fq.gz
```

Then:

```bash
plantomicsgwas graph-genotype --graph graph/pangenome.gfa --samples samples.tsv \
    --reference-paths REF --out graph_genotypes/ --threads 16
```

`--reference-paths` names the backbone in the graph, which defines the
chromosome names and positions in the output VCF.

| Option | Meaning |
|---|---|
| `--ploidy` | `2` (default) or `1` |
| `--min-mapq`, `--min-base-quality` | Minimum read quality used for genotyping; keep the defaults unless you know why |
| `--no-keep-raw-gam` | Delete large intermediate alignment files to save disk space |

The result is one multi-sample VCF for the whole panel.

!!! note "What PlantOmicsGWAS adds in stages 1 and 2"
    These stages run the standard minigraph and vg commands in the right order
    and keep track of the files. Graph construction and genotyping themselves
    are done by those tools; please cite them.

---

## Stage 3 · Association analysis

### What you need

| File | What it is |
|---|---|
| Graph-derived VCF | From stage 2 or from elsewhere (multi-sample, `.vcf.gz`) |
| Phenotypes | A table with a sample column (`IID`, or the first column) and one column per trait. Missing values: `NA`, an empty cell or `-9`. |
| OrthoFinder results *(optional)* | `Orthogroups.tsv` (and `Orthogroups_UnassignedGenes.tsv`), for gene presence/absence |
| Covariates *(optional)* | Same layout as the phenotypes |

Sample names must be the same in the VCF and the phenotype table.

### What happens to the VCF

1. **Unreliable genotypes are blanked out.** A genotype with read depth below
   5 or genotype quality below 20 is set to missing. Graph genotypes of large
   variants are often weakly supported, so this matters more here than in
   SNP data.
2. **Every allele becomes a marker.** A site with alleles A, B and C gives three
   markers, each telling whether an accession carries that allele.
3. **Each marker is labelled** as SNP, indel or SV. A variant is an SV when it
   changes the length by **50 bp or more**.
4. **Rare markers are dropped.** A marker is tested only if at least **5
   accessions** carry it and at least 5 do not. Fewer carriers give unreliable
   p-values.

### The model

All markers (SNP, indel and SV alleles, and gene PAV if given) are tested in
**one mixed linear model**:

- Relatedness is corrected with a kinship matrix computed from the SNP markers
  (or from all markers when the VCF has no SNPs), the same for every marker type.
- By default each chromosome is tested with a kinship that leaves that
  chromosome out (LOCO), which avoids diluting strong signals. Gene PAV markers
  have no position and use the genome-wide kinship.
- **Site tests:** in addition to each allele, all alleles of a multi-allelic
  site are tested together in one test per site. This can find a locus where
  no single allele stands out.

### Run it

Write a configuration file (`config.yaml`):

```yaml
input:
  graph_vcf: graph_genotypes/panel.vcf.gz
  phenotype_file: pheno.txt
  orthogroups_file: orthofinder/Orthogroups.tsv     # optional: gene PAV

output:
  dir: results_pan

steps:
  vcf_pav: true        # VCF -> allele-level markers
  pav_matrix: true     # orthogroups -> gene PAV (remove if you have none)
  pangwas: true        # joint association
  pangwas_plots: true  # Manhattan plot

pangenome:
  trait: StomatalDensity   # the column name in the phenotype table
  pav_source: joint        # test all marker types together
```

```bash
plantomicsgwas-compute run --config config.yaml
```

To run stages 1 and 2 in the same workflow, add `pangenome_graph: true` and
`graph_genotyping: true` to `steps` and give `assemblies_input` (folder of
assemblies), `graph_samples` (the sample table) and `reference_paths` under
`input`. All keys are listed in the [configuration reference](../reference/config.md).

### Settings you may want to change

All go under `pangenome:` in the configuration file.

| Setting | Default | Meaning |
|---|---|---|
| `pav_source` | | `joint` (all marker types together, recommended), `variant` (VCF markers only) or `gene` (gene PAV only) |
| `min_presence_count` / `min_absence_count` | `5` | Minimum accessions that carry / lack a marker. Raise for large panels. |
| `variant_min_dp` / `variant_min_gq` | `5` / `20` | Genotype quality filters (step 1 above) |
| `sv_min_length` | `50` | Length change (bp) from which a variant counts as an SV |
| `max_marker_missingness` | `0.20` | Markers missing in more than this share of accessions are dropped |
| `site_tests` | `true` | Also test all alleles of each site together |
| `loco` | on | Leave-one-chromosome-out kinship |
| `covariates_file` | | A covariate table |
| `joint_method` | `lmm` | `lmm` (mixed model, recommended); `ols` or `logistic` (no kinship: add principal components as covariates) |

## Reading the results

Results are written under the output folder:

| File | What it shows |
|---|---|
| `pangwas_joint_results.csv` | One row per marker: marker type (SNP, indel, SV, PAV) and p-value, with multiple-testing corrections over all markers (`p_bonferroni`, `p_fdr_bh`) and within each marker type |
| `pangwas_joint_sites.csv` | One row per multi-allelic site: the joint test of all its alleles |
| `pangwas_joint_summary.csv` | Per marker type: number of tests, number of significant markers, smallest p-value and **lambda_GC** |
| `pangwas_joint_manhattan.png` | Manhattan plot: where in the genome the significant markers are |
| `pangwas_joint_run.json` | A record of the inputs and settings, for your methods section |

Read lambda_GC **per marker type** in the summary, as explained for
[GWAS](gwas.md#reading-the-results): close to 1.0 is good. To turn significant
markers into loci and candidate genes, see [Loci and candidate genes](loci-genes.md).

## Things to watch

Very divergent accessions
:   If your panel contains a few accessions from a distant species or wild
    relative, many SVs separate them from the rest. If the trait also differs
    in those accessions, these SVs can look associated even with a kinship
    correction. **Always repeat the analysis without the divergent group.**
    Signals that disappear were driven by that group, not by the trait. The
    *Vitis* case study in the [Benchmark](../benchmark.md) shows exactly this.

Panel size
:   SVs and gene PAV are often rare. With fewer than about 100 accessions,
    only a small share of markers pass the 5-carrier rule, and only strong
    effects can be found.

Graph genotype quality
:   Large insertions are harder to genotype from short reads than SNPs. Keep
    the quality filters on, and check the share of missing genotypes.

Report what you did
:   State the graph and genotyping tools and versions, the filters (depth 5,
    quality 20, 5 carriers, SV ≥ 50 bp, or your own values), and the model. The
    run record (`pangwas_joint_run.json`) has them.

## Common questions

Do I need assemblies?
:   No. If you have a graph-derived VCF (for example from a published pangenome
    panel of your crop), start at stage 3.

Can I use only gene presence/absence?
:   Yes: give only the OrthoFinder results and set `pav_source: gene`.

Can I use a normal (linear-reference) VCF here?
:   Yes, set `vcf` instead of `graph_vcf`. You get allele-level coding and site
    tests, but no structural variants beyond those in your VCF.

Why are so few markers tested?
:   Most graph alleles are rare. Check how many accessions carry them; lowering
    `min_presence_count` below 5 is possible but gives unreliable p-values.