# Reads to VCF

This page takes you from **raw sequencing reads** (FASTQ files from the
sequencing company) to **one VCF file** with the genotypes of all your samples
at every variable site. That VCF is the starting point for GWAS and genomic
prediction.

!!! tip "Already have a VCF?"
    Skip this page and go to [VCF quality control](vcf-qc.md).

## What you need

| File | What it is | Where it comes from |
|---|---|---|
| Reference genome (`.fa` or `.fasta`) | The genome sequence of your species | Public databases (Ensembl Plants, Phytozome, NCBI) |
| Reads (`.fastq.gz`) | Raw sequencing reads, one or two files per sample | Your sequencing provider |

Paired-end samples have two files, usually ending in `_R1` and `_R2`
(for example `S01_R1.fastq.gz` and `S01_R2.fastq.gz`). Keep these names: the
tool uses them to pair the files.

## The five steps at a glance

```mermaid
flowchart LR
    A[1 · Index the<br>reference] --> C
    B[2 · Check read<br>quality] --> C[3 · Align reads<br>to the reference]
    C --> D[4 · Clean the<br>alignments]
    D --> E[5 · Call variants<br>in all samples together]
    E --> F[(VCF file)]
```

| Step | In plain words | Done once or per sample? |
|---|---|---|
| 1 · Index the reference | Prepare the genome so reads can be placed on it quickly | **Once** per reference |
| 2 · Check read quality | A report on whether the sequencing went well | Per sample |
| 3 · Align | Find where each read belongs in the genome | Per sample |
| 4 · Clean | Sort the reads, mark PCR duplicates, and compute coverage statistics | Per sample |
| 5 · Call variants | Compare all samples at every position and write the genotypes | **Once**, all samples together |

## Choose how to run it

=== "Easiest: one configuration file (recommended)"

    For more than a few samples, let the **Compute Engine** run all five steps
    for every sample, in the right order, with one command. You write a short
    text file (`config.yaml`) that says where your files are:

    ```yaml
    input:
      reference_fasta: genome/reference.fa
      fastq_dir: reads              # folder with all <sample>_R1/_R2.fastq.gz

    output:
      dir: results

    compute:
      threads: 8                    # how many processor cores to use
      memory: 16G

    steps:
      reference_indexing: true
      fastq_qc: true
      alignment: true
      bam_processing: true
      variant_calling: true
      bcftools_processing: true     # also filters the VCF (next page)
    ```

    Then run:

    ```bash
    plantomicsgwas-compute run --config config.yaml
    ```

    The [Quick start](../quickstart.md) shows a complete example you can copy.
    To send the same work to a university cluster, see
    [HPC and Compute Engine](hpc.md).

=== "Step by step: one command per step"

    Useful to learn what each step does, to test one sample, or to redo a single
    step. The commands are explained one by one below.

=== "With the mouse: graphical interface"

    Open the interface with `plantomicsgwas-gui` and follow the same steps from
    its menus. See [Graphical interface](gui.md).

---

## Step by step

In the examples, the reference is `genome/reference.fa` and the sample is `S01`.
Replace these names with your own.

### Step 1 · Index the reference

```bash
plantomicsgwas ref-index --fasta genome/reference.fa --out genome/
```

This creates helper files next to the genome, used by the aligners and the
variant caller. Do it **once**; reuse the result for every sample and every
future study on the same reference.

You can usually keep the defaults. Optional:

| Option | Use it when |
|---|---|
| `--no-bt2` | You only have long reads (Nanopore, PacBio): skips the short-read index and saves time |
| `--no-mmi` | You only have short reads (Illumina) |

### Step 2 · Check read quality

```bash
plantomicsgwas fastq-qc --reads reads/S01_R1.fastq.gz reads/S01_R2.fastq.gz --out qc/S01
```

This writes a quality report (with FastQC) for the sample. Open it and check
that the read quality is high along the read and that the number of reads is
what you expected. A sample with very few or very poor reads is better left out.

| Option | Meaning |
|---|---|
| `--platform` | Your sequencing technology: `illumina` (default), `ont` / `nanopore`, `pacbio` / `hifi` |

For single-end data, give one file after `--reads`.

### Step 3 · Align reads to the reference

```bash
plantomicsgwas align --ref genome/reference.fa \
    --reads reads/S01_R1.fastq.gz reads/S01_R2.fastq.gz \
    --read-group ID=S01,SM=S01,PL=ILLUMINA \
    --threads 8 --out bam/ --prefix S01
```

The result is a BAM file: every read with its position in the genome.

| Option | Meaning |
|---|---|
| `--platform` | `illumina` (default) uses Bowtie2; `ont`, `pacbio` or `hifi` use Minimap2. The right aligner is chosen for you. |
| `--read-group` | The sample's name **inside** the file. `SM=` is the name that will appear in the VCF and must match the name in your phenotype file. |
| `--threads` | How many processor cores to use. More cores = faster. |

!!! warning "Sample names matter"
    The `SM=` name is how your sample is called in every later file. Use the
    same names as in your phenotype table, without spaces.

### Step 4 · Clean the alignments

```bash
plantomicsgwas preprocess-bam --bam bam/S01.bam --threads 8
```

This sorts the reads by position, marks reads that are copies from PCR
(duplicates, which would otherwise inflate the evidence for a variant), indexes
the file, and writes coverage statistics. The cleaned file is `S01.sm.dedup.bam`, next to the input.

| Option | Meaning |
|---|---|
| `--remove-dups` | Delete duplicate reads instead of only marking them. Not needed: the variant caller ignores marked duplicates. |
| `--no-stats` | Skip the coverage statistics to save time. |

Repeat steps 2–4 for each sample.

### Step 5 · Call variants in all samples together

```bash
plantomicsgwas call --ref genome/reference.fa \
    --bams bam/*.sm.dedup.bam --threads 8 --out vcf/cohort
```

All samples are analysed **together** (joint calling). This is important: at
each position the genotype of every sample is written, including samples that
carry the reference allele, so all samples can be compared fairly.

`bam/*.sm.dedup.bam` means "every cleaned BAM in the folder `bam`".

| Option | Default | Change it when |
|---|---|---|
| `--ploidy` | `2` | Your material is haploid (e.g. doubled haploids treated as haploid: `1`) or polyploid and called as such |
| `--min-mapq` | `20` | Reads with a lower mapping quality (uncertain position) are ignored. Keep the default unless you know why. |
| `--min-baseq` | `13` | Bases with a lower quality are ignored. Keep the default. |
| `--regions` | whole genome | You only want some chromosomes or regions: give a BED file listing them. |

## Result

A compressed VCF (`.vcf.gz`) with all samples. Before using it for GWAS,
**filter it**: remove low-quality sites and unreliable genotypes. That is the
next page, [VCF quality control](vcf-qc.md).

## Common questions

How long does it take?
:   Alignment is the slowest step. It grows with the number of samples and
    their coverage. Use more `--threads`, or run on a cluster
    ([HPC and Compute Engine](hpc.md)), where samples are processed in parallel.

How much disk space do I need?
:   Plan roughly 2–3 times the size of your FASTQ files for the BAM files.
    After the VCF is made and checked, you can archive the BAM files.

A sample failed. Do I have to start again?
:   No. Each step writes its own files, so rerun only the failed step for that sample.

Can I use BAM files made by another pipeline?
:   Yes. Start at step 4 (or step 5 if they are already sorted, indexed and
    duplicate-marked). Make sure each BAM carries the sample name (`SM=`).