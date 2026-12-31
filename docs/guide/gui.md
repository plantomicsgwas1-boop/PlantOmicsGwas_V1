# Graphical interface

The graphical interface runs the same analyses as the command line, with
forms, file pickers and buttons instead of typed commands. It is a good way to
start if you prefer not to use the terminal, or to explore a new dataset.

## Open it

In a terminal, switch on the environment and start the interface:

```bash
conda activate plantomicsgwas
plantomicsgwas-gui
```

!!! info "The interface needs a screen"
    It opens a window, so it runs on a computer with a desktop: your Linux
    workstation, or WSL2 on Windows 11. On a cluster or a server without a
    desktop, use the [configuration file](../quickstart.md) or the
    [command line](../reference/cli.md) instead.

## The window

| Area | What it is for |
|---|---|
| **Left menu** | One page per analysis step, in the order of a study (see below) |
| **Main page** | The form for the selected step: input files, options and a **Run** button |
| **Workspace** | The folder where results are written. Choose it first. |
| **Log window** | Messages while a step runs, and errors if something goes wrong |
| **Results window** | Tables and plots from finished steps, with **Export Results** |

## The pages, and where each is explained

The menu follows the order of a study. Use only the pages you need: for
example, start at *Check VCF File* if you already have a VCF.

| Menu page | What it does | Explained in |
|---|---|---|
| Reference Manager | Prepare (index) the reference genome | [Reads to VCF](reads-to-vcf.md#step-1-index-the-reference) |
| FASTQ QC | Check read quality | [Reads to VCF](reads-to-vcf.md#step-2-check-read-quality) |
| Alignment | Align reads to the reference | [Reads to VCF](reads-to-vcf.md#step-3-align-reads-to-the-reference) |
| Preprocess (samtools) | Sort and mark duplicates | [Reads to VCF](reads-to-vcf.md#step-4-clean-the-alignments) |
| Variant Calling (BAM/VCF) | Call variants in all samples together | [Reads to VCF](reads-to-vcf.md#step-5-call-variants-in-all-samples-together) |
| Preprocess (bcftools) | Clean the VCF | [VCF quality control](vcf-qc.md#step-2-clean-the-vcf) |
| Check VCF File | Quality report of a VCF | [VCF quality control](vcf-qc.md#step-1-look-at-the-vcf) |
| Convert to PLINK | Make the PLINK files | [VCF quality control](vcf-qc.md#step-3-convert-to-plink) |
| LD Analysis | LD decay and LD heatmaps | [Loci and candidate genes](loci-genes.md#adjusting-the-settings) |
| PCA / Kinship | Population structure and relatedness | [GWAS](gwas.md#correcting-for-population-structure) |
| GWAS Analysis | Association for one trait | [GWAS](gwas.md) |
| Batch GWAS | Association for many traits | [GWAS](gwas.md#many-traits-at-once) |
| Genomic Prediction | Predict breeding values | [Genomic prediction](prediction.md) |
| Pangenome Builder | Build a pangenome graph | [Pangenome association](pangenome.md#stage-1-build-a-pangenome-graph-optional) |
| panGWAS | Association with SNPs, indels, SVs and gene presence/absence | [Pangenome association](pangenome.md#stage-3-association-analysis) |
| Settings | Light or dark theme, parallel jobs, memory per run | Below |

The options on each page have the same names and meaning as in the guide pages,
so the explanations and suggested values there apply here too.

## A typical session

1. **Choose the workspace** folder for this study.
2. Open the page of the first step you need (for example *Convert to PLINK*).
3. Pick the input files with the file buttons and set the options.
4. Press the **Run** button (for example *Run GWAS*) and follow the progress in the log window.
5. When it finishes, look at the tables and plots in the results window.
6. Go to the next page. Outputs of one step can be picked as inputs of the next.

## Settings

| Setting | Meaning |
|---|---|
| Night Mode (Dark) | Dark or light appearance; no effect on the analysis |
| Number of jobs to run | How many analysis jobs may run at the same time. Higher is faster but uses more of the computer. |
| Gigabytes of memory per run | Memory each run may use. Lower it if the computer becomes slow or a run stops for lack of memory. |

## Common questions

The window does not open.
:   Check that you are on a computer with a desktop and that the environment is
    switched on. On WSL2, Windows 11 shows Linux windows directly; on older
    Windows versions use the command line instead. See also
    [Troubleshooting](../troubleshooting.md).

Is the result different from the command line?
:   No. Both run the same code with the same defaults.

Can I repeat a GUI analysis later, or on a cluster?
:   Note the settings you used, or move to a [configuration file](../quickstart.md), which
    records every setting and can be rerun at any time.