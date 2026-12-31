# Command-line reference

Every analysis is a subcommand of `plantomicsgwas`:

```bash
plantomicsgwas <subcommand> [options]
```

Type `plantomicsgwas <subcommand> --help` to see the options in the terminal.
Options marked **required** must always be given; the others have sensible defaults.

This page lists every option. **What to choose, and why, is explained in the guide pages** linked under each heading.

!!! tip "Options shared by every subcommand"
    `--quiet` shows fewer messages; `--debug` shows full error details (useful when reporting a problem).

## Overview

| Subcommand | What it does |
|---|---|
| [`ref-index`](#ref-index) | Prepare (index) a reference genome for alignment and variant calling. Run once per reference. |
| [`fastq-qc`](#fastq-qc) | Quality report for the reads of one sample. |
| [`align`](#align) | Align the reads of one sample to the reference (Bowtie2 for short reads, Minimap2 for long reads). |
| [`preprocess-bam`](#preprocess-bam) | Sort an alignment, mark PCR duplicates, index it and compute coverage statistics. |
| [`call`](#call) | Call variants in all samples together and write one multi-sample VCF. |
| [`vcf-prep`](#vcf-prep) | Clean a VCF: remove weak sites, blank out weak genotypes, split multi-allelic sites, sort and index. |
| [`vcf-qc`](#vcf-qc) | Quality report of a VCF: samples, sites, missing data, depth, genotype quality. |
| [`vcf2bed`](#vcf2bed) | Convert a VCF to PLINK files, keeping common markers with few missing genotypes. |
| [`gwas`](#gwas) | Association study for one trait. |
| [`batch-gwas`](#batch-gwas) | Association study for every trait in a table. |
| [`kinship`](#kinship) | Compute a kinship (relatedness) matrix once, to reuse in several GWAS runs. |
| [`gwas-plot`](#gwas-plot) | Draw the Manhattan and QQ plots again from a results table. |
| [`peaks`](#peaks) | Group significant markers into loci and list the genes in each locus. |
| [`annotate`](#annotate) | Add the nearest gene to every row of a results table. |
| [`ld-decay`](#ld-decay) | Plot how linkage disequilibrium (r²) decreases with distance. |
| [`ld-heatmap`](#ld-heatmap) | Heatmap of linkage disequilibrium between markers in a region. |
| [`predict`](#predict) | Genomic prediction of breeding values, with cross-validated accuracy. |
| [`pangenome`](#pangenome) | Build a pangenome graph from genome assemblies (with minigraph). |
| [`graph-genotype`](#graph-genotype) | Genotype a panel on a pangenome graph from short reads (with vg). |

## Reads to VCF

Explained in [Reads to VCF](../guide/reads-to-vcf.md).

### ref-index {#ref-index}

Prepare (index) a reference genome for alignment and variant calling. Run once per reference.

| Option | Meaning | Default |
|---|---|---|
| `--fasta` | Reference FASTA. | **required** |
| `--out` | Output directory. | – |
| `--no-mmi` | Skip minimap2 index. | off |
| `--no-bt2` | Skip bowtie2 index. | off |
| `--no-dict` | Skip sequence dictionary. | off |

### fastq-qc {#fastq-qc}

Quality report for the reads of one sample.

| Option | Meaning | Default |
|---|---|---|
| `--reads` | One (single-end) or two (paired-end) FASTQ files. | **required** |
| `--platform` | Sequencing platform (default: illumina). Choices: `illumina`, `ont`, `nanopore`, `pb`, `pacbio`, `hifi`. | `illumina` |
| `--out` | Output directory for QC artifacts. | – |
| `--sample-max` | Cap reads sampled for stats (default: 1,000,000). | `1000000` |
| `--no-fastqc` | Skip running FastQC even if available on PATH. | off |

### align {#align}

Align the reads of one sample to the reference (Bowtie2 for short reads, Minimap2 for long reads).

| Option | Meaning | Default |
|---|---|---|
| `--ref` | Reference FASTA or Minimap2 .mmi. | **required** |
| `--reads` | Single-end (R1) or paired-end (R1 R2). | **required** |
| `--platform` | Read type. 'illumina'/'short' -> Bowtie2; others -> Minimap2. Choices: `illumina`, `short`, `ont`, `nanopore`, `pb`, `pacbio`, `hifi`, `long`. | `illumina` |
| `--threads` | Number of processor cores to use. | `8` |
| `--read-group` | Comma-separated key=value pairs, e.g. ID=S1,SM=S1,PL=ILLUMINA | – |
| `--keep-sam` | Keep intermediate SAM file. | off |
| `--out` | Output directory. | – |
| `--prefix` | Output filename prefix. | – |

### preprocess-bam {#preprocess-bam}

Sort an alignment, mark PCR duplicates, index it and compute coverage statistics.

| Option | Meaning | Default |
|---|---|---|
| `--bam` | Input BAM/SAM/CRAM. | **required** |
| `--prefix` | Output prefix (default: <bam>.sm). | – |
| `--threads` | Number of processor cores to use. | `4` |
| `--remove-dups` | Remove duplicates instead of marking them. | off |
| `--no-stats` | Skip flagstat/stats/idxstats/depth. | off |
| `--keep-temps` | Keep intermediate files. | off |

### call {#call}

Call variants in all samples together and write one multi-sample VCF.

| Option | Meaning | Default |
|---|---|---|
| `--ref` | Reference FASTA (must be indexed). | **required** |
| `--bams` | One or more sorted BAMs. | **required** |
| `--out` | Output prefix (default: <bam_dir>/calls). | – |
| `--regions` | BED of regions to restrict calling. | – |
| `--threads` | Number of processor cores to use. | `8` |
| `--min-baseq` | Bases with a lower quality are ignored. | `13` |
| `--min-mapq` | Reads with a lower mapping quality are ignored. | `20` |
| `--ploidy` | Ploidy used for genotype calling. | `2` |
| `--split` | Split multi-sample VCF after calling. | off |

## VCF quality control

Explained in [VCF quality control](../guide/vcf-qc.md).

### vcf-prep {#vcf-prep}

Clean a VCF: remove weak sites, blank out weak genotypes, split multi-allelic sites, sort and index.

| Option | Meaning | Default |
|---|---|---|
| `--vcf` | Input VCF/VCF.gz. | **required** |
| `--out` | Output prefix. | – |
| `--ref` | Reference FASTA (for left-align). | – |
| `--regions` | BED file of regions to restrict the analysis to. | – |
| `--no-split-multi` | Do not split multi-allelic sites. | off |
| `--no-left-align` | Do not left-align indels. | off |
| `--no-sort` | Do not sort the output. | off |
| `--no-set-id` | Do not give variants an ID. | off |
| `--no-index` | Do not index the output. | off |
| `--min-qual` | Keep sites with QUAL >= this value (e.g. 30). | – |
| `--min-gt-dp` | Set genotypes with FORMAT/DP below this to missing (e.g. 5). | – |
| `--min-gt-gq` | Set genotypes with FORMAT/GQ below this to missing (e.g. 20). | – |
| `--filter-expr` | Extra bcftools site expression to keep, e.g. 'INFO/DP>=10'. Combined with --min-qual using AND. | – |
| `--remove-filtered` | Remove sites whose FILTER column is not PASS. | off |
| `--keep-temps` | Keep intermediate files. | off |
| `--fill-tags` | Add allele count and frequency tags (bcftools +fill-tags). | off |

### vcf-qc {#vcf-qc}

Quality report of a VCF: samples, sites, missing data, depth, genotype quality.

| Option | Meaning | Default |
|---|---|---|
| `--vcf` | Input VCF file. | **required** |
| `--out-text` | Write human-readable report. | – |
| `--out-json` | Write JSON report. | – |
| `--max-sites` | Maximum sites to scan. | `200000` |
| `--min-sites` | Minimum sites required for full score. | `5000` |

### vcf2bed {#vcf2bed}

Convert a VCF to PLINK files, keeping common markers with few missing genotypes.

| Option | Meaning | Default |
|---|---|---|
| `--vcf` | One or more VCF/VCF.gz files, or a single directory containing chromosome-level VCFs (common in pangenome workflows). Multiple inputs are concatenated via bcftools before conversion. | **required** |
| `--out` | Output PLINK prefix. | **required** |
| `--maf` | Minimum minor allele frequency. | `0.05` |
| `--geno` | Maximum share of missing genotypes per marker. | `0.1` |
| `--keep` | --keep ID file (FID IID). | – |

## GWAS

Explained in [GWAS](../guide/gwas.md).

### gwas {#gwas}

Association study for one trait.

| Option | Meaning | Default |
|---|---|---|
| `--bed` | PLINK prefix or .bed/.bim/.fam path. | **required** |
| `--pheno` | Phenotype file (FID IID Value). | **required** |
| `--algo` | Statistical model to use. Choices: `FaST-LMM`, `Linear regression`, `FarmCPU`, `RandomForest`, `XGBoost`, `Ridge`, `GLM-PLINK2`, `SAIGE`. | **required** |
| `--out` | Output directory for results & plots. | **required** |
| `--cov` | Covariates file (optional). | – |
| `--pcs` | Number of genotype principal components (LD-pruned) added as covariates. Default: 3 for Linear regression, GLM-PLINK2 and SAIGE; 0 for FaST-LMM (kinship) and ML methods. Use 0 to disable. | – |
| `--kinship` | Pre-computed kinship .npy with a companion .iid.tsv (see the 'kinship' command). FaST-LMM only. | – |
| `--farmcpu-max-iter` | FarmCPU: maximum number of FEM/REM iterations (default 10). | `10` |
| `--peaks` | Clump significant markers into loci (gwas_loci.csv). | off |
| `--gtf` | GTF/GFF3 (gz ok): clump into loci and list candidate genes (gwas_loci.csv, gwas_locus_genes.csv). Implies --peaks. | – |
| `--clump-p1` | Lead-marker threshold (default: Bonferroni 0.05 / markers tested). | – |
| `--clump-p2` | Threshold for markers joining a locus (default 0.01). | `0.01` |
| `--clump-r2` | Minimum r2 with the lead marker (default 0.2). | `0.2` |
| `--clump-kb` | Maximum distance from the lead marker in kb (default 250). | `250.0` |
| `--flank-kb` | Flank added to each locus when listing genes (default 10 kb). | `10.0` |
| `--kinship-method` | FaST-LMM kinship when --kinship is not given. 'vanraden' (default): VanRaden (2008) method 1, one genome-wide matrix (kinship_vanraden.npy is written next to the results). 'loco': FaST-LMM standardised-genotype kinship with leave-one-chromosome-out ('fastlmm' is the same). Choices: `vanraden`, `loco`, `fastlmm`. | `vanraden` |
| `--gb-goal` | RAM target in GB for reading genotypes in blocks (FaST-LMM, linear regression). 0 = default: FaST-LMM chooses itself, linear regression uses 0.1. | `0` |
| `--test-size` | Share of samples hidden in each cross-validation fold (0.2 = 5 folds). | `0.3` |
| `--estimators` | Number of trees (RandomForest, XGBoost). | `200` |
| `--models` | Number of repeated cross-validation runs (fold count is derived from --test-size). | `1` |
| `--max-depth` | Maximum tree depth (XGBoost). | `3` |
| `--alpha` | Ridge alpha. | `1.0` |
| `--jobs` | Parallel jobs (-1 = all). | `-1` |
| `--aggregation` | How to aggregate per-iteration scores. Choices: `sum`, `mean`, `median`, `max`, `min`. | `sum` |
| `--no-plots` | Do not draw plots. | off |
| `--plot-top-n` | Plot only the first N result rows (0 = all markers). Significance lines are always Bonferroni-based (0.05/M and 1/M). --plot-limit is a deprecated alias. | `0` |
| `--region` | Plot region only, e.g. '1:1000000-2000000' or 'chr5'. | – |
| `--title-suffix` | Extra text in plot titles. | – |

### batch-gwas {#batch-gwas}

Association study for every trait in a table.

| Option | Meaning | Default |
|---|---|---|
| `--bed` | PLINK files, given by their shared name (e.g. plink/cohort). | **required** |
| `--pheno` | Multi-trait phenotype file: FID,IID,Trait1,Trait2,... | **required** |
| `--algo` | Statistical method. Choices: `FaST-LMM`, `Linear regression`, `FarmCPU`, `RandomForest`, `XGBoost`, `Ridge`, `GLM-PLINK2`, `SAIGE`. | **required** |
| `--out` | Output folder or file name prefix. | **required** |
| `--cov` | Covariate table. | – |
| `--pcs` | Genotype PCs added as covariates (computed once for all traits). Default: 3 for Linear regression, GLM-PLINK2 and SAIGE; 0 otherwise. Use 0 to disable. | – |
| `--jobs` | Parallel jobs (-1 = all cores). | `-1` |
| `--gb-goal` | Memory target in GB for reading genotypes in blocks (0 = automatic). | `0` |
| `--test-size` | Share of samples hidden in each cross-validation fold (0.2 = 5 folds). | `0.3` |
| `--estimators` | Number of trees (RandomForest, XGBoost). | `200` |
| `--models` | Number of repeated cross-validation runs (ML methods). | `1` |
| `--max-depth` | Maximum tree depth (XGBoost). | `3` |
| `--alpha` | Ridge alpha. | `1.0` |
| `--kinship` | Pre-computed kinship matrix (FaST-LMM only). | – |
| `--kinship-method` | FaST-LMM kinship when --kinship is not given. 'vanraden' (default): VanRaden (2008) method 1, one genome-wide matrix (kinship_vanraden.npy is written next to the results). 'loco': FaST-LMM standardised-genotype kinship with leave-one-chromosome-out ('fastlmm' is the same). Choices: `vanraden`, `loco`, `fastlmm`. | `vanraden` |
| `--aggregation` | How scores from repeated runs are combined (machine-learning methods). Choices: `sum`, `mean`, `median`, `max`, `min`. | `sum` |
| `--snp-limit` | Plot only the first N result rows per trait (all markers are always tested). | – |

### kinship {#kinship}

Compute a kinship (relatedness) matrix once, to reuse in several GWAS runs.

| Option | Meaning | Default |
|---|---|---|
| `--bed` | PLINK prefix or .bed file. | **required** |
| `--out` | Output .npy (an .iid.tsv is written beside it). | **required** |
| `--maf` | Minimum MAF of markers used. | `0.01` |

### gwas-plot {#gwas-plot}

Draw the Manhattan and QQ plots again from a results table.

| Option | Meaning | Default |
|---|---|---|
| `--gwas-csv` | GWAS results table (CSV). | **required** |
| `--out` | Output directory. | **required** |
| `--algo` | Algorithm label (used for axis/title). | `FaST-LMM` |
| `--top-n` | Plot only the first N rows of the CSV (0 = all markers). --limit is a deprecated alias. | `0` |
| `--region` | Region to plot, e.g. 5 or 5:1000000-2000000. | – |
| `--title-suffix` | Extra text in plot titles. | – |

## Loci, genes and LD

Explained in [Loci and candidate genes](../guide/loci-genes.md).

### peaks {#peaks}

Group significant markers into loci and list the genes in each locus.

| Option | Meaning | Default |
|---|---|---|
| `--gwas-csv` | Association results (CSV). | **required** |
| `--bed` | PLINK prefix for LD (r2); without it loci are formed by distance only. | – |
| `--gtf` | GTF/GFF3 (gz ok) for candidate genes. | – |
| `--out` | Output prefix (default: next to --gwas-csv). | – |
| `--snp-col` | Column with the marker name. | `SNP` |
| `--chr-col` | Column with the chromosome. | `Chr` |
| `--pos-col` | Column with the position. | `ChrPos` |
| `--p-col` | Column with the p-value. | `PValue` |
| `--clump-p1` | Lead-marker threshold (default: Bonferroni 0.05 / markers tested). | – |
| `--clump-p2` | Threshold for markers joining a locus (default 0.01). | `0.01` |
| `--clump-r2` | Minimum r2 with the lead marker (default 0.2). | `0.2` |
| `--clump-kb` | Maximum distance from the lead marker in kb (default 250). | `250.0` |
| `--flank-kb` | Flank added to each locus when listing genes (default 10 kb). | `10.0` |

### annotate {#annotate}

Add the nearest gene to every row of a results table.

| Option | Meaning | Default |
|---|---|---|
| `--gwas-csv` | GWAS results table (CSV). | **required** |
| `--gtf` | GTF or GFF (gz ok). | **required** |
| `--out` | Output CSV path. | – |
| `--window-kb` | Window size in kb. | `50` |
| `--chr-col` | Column with the chromosome. | `Chr` |
| `--pos-col` | Column with the position. | `ChrPos` |

### ld-decay {#ld-decay}

Plot how linkage disequilibrium (r²) decreases with distance.

| Option | Meaning | Default |
|---|---|---|
| `--bed` | PLINK prefix. | – |
| `--vcf` | VCF as input (PLINK will read it directly). | – |
| `--out` | Output prefix. | **required** |
| `--window-kb` | Window size in kb. | `500` |
| `--window-snps` | Maximum number of markers apart for LD pairs. | `5000` |
| `--max-dist-kb` | Largest distance shown, in kb. | `1000` |
| `--min-r2` | Smallest r² reported. | `0.1` |
| `--region` | Region to plot, e.g. 5 or 5:1000000-2000000. | – |
| `--keep-samples` | File listing the samples to use. | – |

### ld-heatmap {#ld-heatmap}

Heatmap of linkage disequilibrium between markers in a region.

| Option | Meaning | Default |
|---|---|---|
| `--bed` | PLINK prefix. | – |
| `--vcf` | VCF input. | – |
| `--out` | Output prefix. | **required** |
| `--region` | Region to plot, e.g. '1:1000000-2000000'. | – |
| `--window-snps` | Maximum number of markers apart for LD pairs. | `1000` |
| `--min-r2` | Smallest r² reported. | `0.0` |
| `--max-snps` | Down-sample to this many SNPs for plotting. | `500` |
| `--keep-samples` | File listing the samples to use. | – |

## Genomic prediction

Explained in [Genomic prediction](../guide/prediction.md).

### predict {#predict}

Genomic prediction of breeding values, with cross-validated accuracy.

| Option | Meaning | Default |
|---|---|---|
| `--bed` | PLINK files, given by their shared name (e.g. plink/cohort). | **required** |
| `--pheno` | Phenotype table. | **required** |
| `--model` | Prediction model. Choices: `LMM`, `GBLUP`, `RandomForest`, `XGBoost`, `Ridge`. | **required** |
| `--out` | Output directory. | **required** |
| `--out-name` | Output CSV filename (default: gp_predictions.csv). | – |
| `--test-size` | Share of samples hidden in each cross-validation fold (0.2 = 5 folds). | `0.3` |
| `--estimators` | Number of trees (RandomForest, XGBoost). | `200` |
| `--models` | Number of repeated cross-validation runs (fold count is derived from --test-size). | `5` |
| `--max-depth` | XGBoost maximum tree depth. | `3` |
| `--alpha` | Fixed Ridge penalty. For a penalty estimated by REML (lambda = s2_e/s2_u) use --model GBLUP. | `1.0` |
| `--jobs` | Parallel jobs (-1 = all cores). | `-1` |
| `--no-plots` | Do not draw plots. | off |

## Pangenome

Explained in [Pangenome association](../guide/pangenome.md).

### pangenome {#pangenome}

Build a pangenome graph from genome assemblies (with minigraph).

| Option | Meaning | Default |
|---|---|---|
| `--assemblies` | Directory containing assembly FASTAs or another assembly input accepted by the builder. | **required** |
| `--out` | Output directory. | **required** |
| `--mode` | `full` uses all assemblies; `fast` uses a subset. Choices: `full`, `fast`. | `full` |
| `--subset-n` | Maximum number of selected assemblies in fast mode (default: 25). | `25` |
| `--threads` | Number of processor cores to use. | `8` |
| `--preset` | Minigraph preset passed through the graph builder. | `ggs` |
| `--backbone-strategy` | Automatic backbone selection strategy when --backbone is not supplied. Choices: `largest`, `first`. | `largest` |
| `--backbone` | Explicit backbone assembly FASTA. Overrides automatic backbone selection. | – |
| `--vg-gzip-only` | Keep only the gzip-compressed VG output when supported by the builder. | off |

### graph-genotype {#graph-genotype}

Genotype a panel on a pangenome graph from short reads (with vg).

| Option | Meaning | Default |
|---|---|---|
| `--graph` | Input pangenome graph in GFA, VG, or GBZ form supported by the graph-genotyping module. | **required** |
| `--samples` | Tab-delimited sample manifest with sample_id, read1, and optional read2 columns. | **required** |
| `--reference-paths` | Explicit graph reference/backbone path names defining VCF coordinates. | **required** |
| `--out` | Output directory. | **required** |
| `--threads` | Number of processor cores to use. | `8` |
| `--min-mapq` | Reads with a lower mapping quality are ignored. | `0` |
| `--min-base-quality` | Bases with a lower quality are ignored. | `0` |
| `--ploidy` | Ploidy used for genotype calling. Choices: `1`, `2`. | `2` |
| `--no-keep-raw-gam` | Delete raw/intermediate GAM files after successful sample genotyping. | off |
| `--keep-raw-vcf` | Keep uncompressed raw per-sample and graph-site VCF intermediates. | off |

## Other programs

| Program | What it does | Explained in |
|---|---|---|
| `plantomicsgwas-compute` | Runs a whole study from a configuration file, locally or on a cluster (`run`, `write-job`, `submit`, `status`, `cancel`, `cluster-info`, `list-steps`) | [HPC and Compute Engine](../guide/hpc.md) |
| `plantomicsgwas-gui` | Opens the graphical interface | [Graphical interface](../guide/gui.md) |
| `plantomicsgwas-setup-env` | Installs the external tools into a conda environment | [Installation](../installation.md) |

!!! note "Pangenome association"
    The pangenome association analysis (panGWAS) has no subcommand of its own. Run it from a
    [configuration file](../guide/pangenome.md#run-it) or the [graphical interface](../guide/gui.md).