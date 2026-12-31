# VCF quality control

A raw VCF contains real variants **and** errors: sites called from a few poor
reads, genotypes with almost no read support, and very rare variants that
carry little information. This page shows how to **look at** your VCF, **clean**
it, and **convert** it to the PLINK format used by GWAS and genomic prediction.

!!! info "Where does my VCF come from?"
    Either from the previous page ([Reads to VCF](reads-to-vcf.md)) or from
    anywhere else: a sequencing provider, a public panel, a SNP array exported
    to VCF. All of them can start here.

## The three steps at a glance

```mermaid
flowchart LR
    A[(Raw VCF)] --> B[1 · Look at it<br>quality report]
    B --> C[2 · Clean it<br>remove weak sites<br>and genotypes]
    C --> D[3 · Convert to PLINK<br>remove rare and<br>incomplete markers]
    D --> E[(Ready for GWAS<br>and prediction)]
    C -. check again .-> B
```

| Step | In plain words | Command |
|---|---|---|
| 1 · Look | A report: how many samples and sites, how much is missing, read depth, genotype quality | `vcf-qc` |
| 2 · Clean | Remove sites with low quality and blank out genotypes with too few reads | `vcf-prep` |
| 3 · Convert | Make the PLINK files, keeping only common markers with few missing genotypes | `vcf2bed` |

A good habit: run step 1 **before and after** step 2, to see what the cleaning changed.

!!! tip "Running the full workflow from a configuration file?"
    Steps 2 and 3 are already in it (`bcftools_processing` and `vcf_to_plink`).
    The [configuration equivalent](#the-same-in-a-configuration-file) is at the
    end of this page. The explanations below still tell you which values to choose.

---

## Step 1 · Look at the VCF

```bash
plantomicsgwas vcf-qc --vcf vcf/cohort.vcf.gz --out-text qc/raw_report.txt
```

The report is printed on screen and saved to the text file. It tells you:

| Item in the report | What it means | What to look for |
|---|---|---|
| Samples, variant records | How many accessions and sites the file holds | The numbers you expected |
| Variant composition | SNPs, indels, structural variants | Mostly SNPs for a standard study |
| Site and sample missingness | Share of genotypes that are blank | A sample with far more missing data than the others may have failed |
| Read depth (DP) and genotype quality (GQ) | How many reads, and how confident, each genotype is | Medians that are very low mean many genotypes are guesses |
| Ti/Tv, allele frequency, multi-allelic sites | Descriptive statistics of the variants | Compare with other studies of your species |
| Genotype completeness score (0–100) | 100 minus the average share of missing genotypes | Higher is more complete |

The report **describes** your data. It does not judge it with fixed cut-offs,
because no single threshold suits every species, population or sequencing depth.
Use it to choose the cleaning values in step 2.

| Option | Meaning |
|---|---|
| `--out-text` / `--out-json` | Save the report as a readable text file / as a file for other programs |
| `--max-sites` | For large files, statistics are computed on a random sample of this many sites (default 200,000). That is enough for a reliable picture. |

## Step 2 · Clean the VCF

```bash
plantomicsgwas vcf-prep --vcf vcf/cohort.vcf.gz --ref genome/reference.fa \
    --min-qual 30 --min-gt-dp 5 --min-gt-gq 20 \
    --out vcf/cohort.clean
```

This removes weak **sites** and blanks out weak **genotypes**:

| Option | What it does | Suggested start | Raise it / lower it when |
|---|---|---|---|
| `--min-qual` | Keeps a site only if the caller's confidence that it is a real variant (QUAL) is at least this value | `30` | Raise for very deep data; lower for very shallow data |
| `--min-gt-dp` | A genotype supported by fewer reads than this becomes **missing** | `5` | Lower (e.g. `3`) for low-coverage sequencing, where `5` would blank out too much |
| `--min-gt-gq` | A genotype with a confidence (GQ) below this becomes **missing** | `20` | Keep `20` unless the report shows most genotypes below it |

"Becomes missing" means the genotype is set to unknown (`./.`); the sample and
the site stay in the file. This is safer than guessing.

The command also tidies the file without any option from you:

- it splits sites with several alternative alleles into one record per allele,
- it lines indels up consistently against the reference (this needs `--ref`),
- it sorts the file, gives every variant an ID, and indexes it.

These are good defaults; switch one off only if you have a reason
(`--no-split-multi`, `--no-left-align`, `--no-sort`, `--no-set-id`).

Other options:

| Option | Use it when |
|---|---|
| `--regions file.bed` | You want to keep only some chromosomes or regions |
| `--filter-expr` | You want an extra rule on sites, for example `'INFO/DP>=10'` (total depth at least 10). It is combined with `--min-qual`. |
| `--remove-filtered` | Your VCF already marks bad sites in its FILTER column (e.g. from another pipeline) and you want them removed |

Then run step 1 again on `vcf/cohort.clean.vcf.gz` and compare the reports.

## Step 3 · Convert to PLINK

```bash
plantomicsgwas vcf2bed --vcf vcf/cohort.clean.vcf.gz --maf 0.05 --geno 0.10 --out plink/cohort
```

This writes three PLINK files with the same name and different endings
(`cohort.bed`, `cohort.bim`, `cohort.fam`). Together they are your genotype
data for [GWAS](gwas.md) and [genomic prediction](prediction.md). Later commands
refer to them by the shared name, `plink/cohort`.

Two filters are applied:

| Option | What it does | Default | Change it when |
|---|---|---|---|
| `--maf` | Removes markers whose rarer allele is found in less than this share of samples. Rare variants give unreliable association tests in a small panel. | `0.05` (5 %) | Large panels (over ~1,000 samples) can use `0.01` |
| `--geno` | Removes markers missing in more than this share of samples | `0.10` (10 %) | Lower (`0.05`) for stricter data; higher if many markers are lost |

Other options:

| Option | Use it when |
|---|---|
| `--keep samples.txt` | You want only some samples. The file has two columns per line, family ID and sample ID (`FID IID`); for plant panels both are usually the accession name. |
| several files after `--vcf`, or a folder | Your VCF comes as one file per chromosome. They are joined for you. |

!!! warning "Same names in genotypes and phenotypes"
    The sample names in the VCF must match those in your phenotype file. A
    sample that is in one file but not the other is left out of the analysis.

---

## The same in a configuration file

In `config.yaml`, the cleaning and conversion steps read these sections:

```yaml
steps:
  bcftools_processing: true     # step 2
  vcf_quality: true             # step 1, on the cleaned VCF
  vcf_to_plink: true            # step 3

bcftools_processing:
  filter_expr: "QUAL>=30"       # same as --min-qual 30
  min_genotype_dp: 5            # same as --min-gt-dp 5
  min_genotype_gq: 20           # same as --min-gt-gq 20

vcf_to_plink:
  maf: 0.05
  geno: 0.10
```

To start the workflow from your own VCF instead of reads, switch the read
steps off and name the file in `input` (see the
[configuration reference](../reference/config.md)).

## Common questions

How strict should I be?
:   Strict enough that the report no longer shows samples or sites with
    extreme missing data, but not so strict that you lose most markers. If
    a filter removes more than half of your sites, relax it and compare.

A few samples have much more missing data than the others. What do I do?
:   They probably had poor sequencing. Remove them with `--keep` (list only
    the good samples) and mention it in your methods.

My data come from a SNP array or GBS. Does this apply?
:   Yes. Arrays usually have no read depth, so skip `--min-gt-dp` and
    `--min-gt-gq`; `--maf` and `--geno` still apply.

Where do structural variants and pangenome VCFs go?
:   Not here. Graph-derived VCFs with structural variants have their own
    quality filters in [Pangenome association](pangenome.md).