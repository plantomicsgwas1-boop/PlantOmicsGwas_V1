# Output files

This page tells you **where each result is written and what is inside**.
All files are ordinary formats: tables (`.csv`, `.tsv`) open in Excel or R,
plots are images (`.png`) or PDFs, and genomic files (BAM, VCF, PLINK) open in
the usual tools (IGV, bcftools, PLINK, TASSEL).

## Results of a configuration-file run

When you run a study with `plantomicsgwas-compute`, everything goes into the
folder named in `output: dir:`, one subfolder per step:

```text
results/
├── reference_index/     reference genome indexes
├── fastq_qc/            read quality reports
├── alignment/           aligned reads (BAM)
├── bam_processing/      cleaned BAM files and coverage statistics
├── variants/            raw and cleaned VCF
├── quality/             VCF quality report
├── plink/               genotype files for GWAS and prediction
├── gwas/                GWAS results and plots
├── batch_gwas/          GWAS of every trait
├── prediction/          genomic prediction
├── ld/                  LD decay, LD heatmap, diversity
├── annotation/          nearest gene for every marker
├── pangenome/           pangenome graph, genotypes and association
├── plots/               summary plots
├── logs/                one log file per step
└── checkpoints/         records of finished steps (used by resume)
```

A folder only appears if its step was run.

### Folder by folder

reference_index/
:   Index files of the reference genome (for Bowtie2, Minimap2 and samtools).
    Reusable for every study on the same reference.

fastq_qc/
:   `fastq_qc_summary.tsv`, one line per sample (read counts, length, quality,
    GC), and a folder per sample with the FastQC report.

alignment/ and bam_processing/
:   One BAM file per sample. Those in `bam_processing/` are sorted,
    duplicate-marked and indexed, with coverage statistics next to them
    (`.flagstat.txt`, `.stats.txt`, `.depth.txt`). These are the files to open
    in IGV.

variants/
:   `raw_variants.vcf.gz`: all samples, as called.
    `filtered_variants.vcf.gz`: after cleaning ([VCF quality control](../guide/vcf-qc.md)).
    This is the VCF to share or archive.

quality/
:   `vcf_quality_report.txt`: the readable quality report.
    `vcf_quality_report.json` and `vcf_quality_distributions.json`: the same
    numbers for other programs.

plink/
:   `genotypes.bed`, `genotypes.bim`, `genotypes.fam`: the genotype data used
    by GWAS and prediction, and `genotypes.variant_map.tsv`, which links PLINK
    marker names back to the original VCF positions.

gwas/
:   `gwas_results.csv`, `manhatten_plot.png`, `qq_plot.png`, and the kinship
    matrix when one was computed. See [Reading the results](../guide/gwas.md#reading-the-results).

batch_gwas/
:   The same files for each trait.

prediction/
:   `genomic_prediction_results.csv` (cross-validated predictions) with
    `_metrics.csv` (accuracy) and `_final_predictions.csv` (predictions for
    every line) next to it, and the scatter and Bland–Altman plots. See
    [Reading the results](../guide/prediction.md#reading-the-results).

ld/
:   Subfolders `ld_decay/`, `ld_heatmap/` and `diversity/` with the plots and tables.

annotation/
:   `gwas_annotated.csv`: the GWAS results with the nearest gene for every marker.

pangenome/
:   `graph_build/`: the pangenome graph (`pangenome.gfa`).
    `graph_genotyping/`: the graph-derived VCF of the panel.
    `variant_pav_matrix.csv` and `variant_pav_annotation.tsv`: the allele-level
    markers and their type (SNP, indel, SV), position and site.
    `gene_pav_matrix.csv`, `gene_copy_number.csv`, `gene_pav_annotation.tsv`:
    gene presence/absence and copy number.
    `pangwas_joint_*` files: the association results. See
    [Reading the results](../guide/pangenome.md#reading-the-results).

plots/
:   `phenotype_statistics.pdf` and `genotype_statistics.pdf`: overview plots of
    the trait and the markers.

logs/
:   One log file per step, with the commands that were run and any messages.
    **The first place to look when a step fails.**

checkpoints/
:   Small records of finished steps, used by `resume: true`. Delete a step's
    record to force it to run again.

## Results of single commands

When you run a single `plantomicsgwas` command, files go where you point
`--out`, with these names:

| Command | Main output files |
|---|---|
| `align` | `<prefix>.bam` |
| `preprocess-bam` | `<sample>.sm.dedup.bam` and coverage statistics |
| `call` | `<out>.vcf.gz` |
| `vcf-prep` | `<out>.vcf.gz` |
| `vcf-qc` | Report on screen, and in the files named by `--out-text` / `--out-json` |
| `vcf2bed` | `<out>.bed`, `<out>.bim`, `<out>.fam` |
| `gwas` | `gwas_results.csv`, `manhatten_plot.png`, `qq_plot.png`, `phenotype_used.tsv` (the phenotype table as used); with `--peaks` or `--gtf` also `gwas_loci.csv` and `gwas_locus_genes.csv` |
| `peaks` | `<out>_loci.csv`, `<out>_locus_genes.csv` |
| `annotate` | `<results>_annotated.csv` |
| `predict` | `gp_predictions.csv`, `phenotype_used.tsv`, `gp_predictions_metrics.csv`, `gp_predictions_final_predictions.csv`, plots |
| `kinship` | `<out>.npy` and `<out>.iid.tsv` |

At the end of each command, a short summary is printed with the paths of the files it wrote.

## What to keep, what to share

| Keep or share | Why |
|---|---|
| The configuration file | Records every setting; lets you or a reviewer repeat the analysis |
| `variants/filtered_variants.vcf.gz` | The genotypes; deposit with your publication |
| Results tables and plots | Your findings |
| `logs/` | Proof of what was run, with versions |

BAM files are large. Once the VCF is final and checked, archive them or
keep only the raw reads, from which they can be remade.