# Quick start

This example runs a complete study on a small simulated population: reads of
60 samples are aligned, called, filtered and converted to PLINK, then GWAS,
genomic prediction and gene annotation are run. It takes a few minutes on a
laptop with 2 threads and 4 GB of memory.

You need a working [installation](installation.md) and a copy of the
repository's `examples/e2e` folder.

<video src="../assets/quickstart_demo.mp4" autoplay loop muted playsinline controls style="width:100%;border-radius:8px"></video>

*The whole example on a laptop. Terminal: real output of PlantOmicsGWAS 1.3.1,
with the longer steps sped up; the top hit is the simulated causal SNP at
chr1:30000, inside the simulated causal gene. The Manhattan plot on the right
uses simulated data, for illustration.*

## 1. Make the data

```bash
cd examples/e2e
python make_data.py
```

This writes `data/`:

| File | Content |
|---|---|
| `reference/genome.fa` | 2 chromosomes, 60 kb each |
| `fastq/<sample>_R1/_R2.fastq.gz` | Paired-end 2 × 100 bp reads, about 8× per sample |
| `samples.tsv` | Sample name and read files |
| `pheno.txt` | Phenotype (`FID IID value`) controlled by one causal SNP |
| `genes.gtf` | One gene around the causal SNP, plus decoys |
| `truth.tsv` | Every simulated SNP and its genotypes |

The causal SNP is at **chr1:30000**. Options: `--samples`, `--chrom-length`,
`--coverage`, `--seed`, `--out`.

## 2. Run the workflow

```bash
plantomicsgwas-compute run --config config.yaml
```

`config.yaml` names the inputs, the output folder and the steps to run:

```yaml
input:
  reference_fasta: data/reference/genome.fa
  fastq_dir: data/fastq          # pairs <sample>_R1 / <sample>_R2 by name
  phenotype_file: data/pheno.txt
  gff_file: data/genes.gtf

output:
  dir: results

steps:
  reference_indexing: true
  fastq_qc: true
  alignment: true
  bam_processing: true
  variant_calling: true
  bcftools_processing: true
  vcf_to_plink: true
  gwas: true
  genomic_prediction: true
  annotation: true

gwas:
  method: FaST-LMM
```

Turn a step off with `false` to skip it, or start from your own files (for
example a VCF) by switching the earlier steps off. All keys are listed in the
[configuration reference](reference/config.md).

## 3. Look at the results

Each step writes to its own folder under `results/`, for example
`alignment/`, `bam_processing/`, `gwas/`, `prediction/`, `annotation/`,
`plots/` and `logs/`. What each file contains is described in
[Output files](reference/outputs.md).

Check that the GWAS found the simulated signal: the top hit in the GWAS results
should sit at chr1:30000, and the annotated table should name the gene around
it.

## 4. Run it on a cluster

Fill the `hpc` section of `config.yaml` (scheduler, partition, CPUs, memory,
time, and a conda environment or container), then:

```bash
plantomicsgwas-compute write-job --config config.yaml   # write the job script only
plantomicsgwas-compute submit --config config.yaml      # write and submit it
plantomicsgwas-compute status --config config.yaml      # follow the job
```

See [HPC and Compute Engine](guide/hpc.md) for schedulers and containers.

## Other ways to run the same steps

=== "Command line"

    Each step is also a subcommand of `plantomicsgwas`. For example, GWAS and
    candidate loci from existing PLINK files:

    ```bash
    plantomicsgwas gwas --bed data --pheno pheno.txt --algo FaST-LMM --out results/
    plantomicsgwas peaks --gwas-csv results/gwas_results.csv --bed data \
        --gtf genes.gff3 --out loci/trait1
    ```

    All subcommands: [CLI reference](reference/cli.md).

=== "Graphical interface"

    ```bash
    plantomicsgwas-gui
    ```

    See [Graphical interface](guide/gui.md).

## Where next

- Your own reads: [Reads to VCF](guide/reads-to-vcf.md)
- Your own VCF: [VCF quality control](guide/vcf-qc.md), then [GWAS](guide/gwas.md)
- Structural variants and gene presence/absence: [Pangenome association](guide/pangenome.md)