# GWAS

A genome-wide association study (GWAS) tests every marker for a link with
your trait. The result is a list of markers with a p-value each, a Manhattan
plot that shows where in the genome the signals are, and a QQ plot that shows
whether the test is well calibrated.

## What you need

| File | What it is |
|---|---|
| Genotypes | The three PLINK files (`.bed`, `.bim`, `.fam`) from [VCF quality control](vcf-qc.md). You refer to them by their shared name, e.g. `plink/cohort`. |
| Phenotypes | A table with one row per accession and one column per trait (format below) |
| Covariates *(optional)* | A table of other factors to account for, such as location or year |

### The phenotype table

A plain text table (tab, space or comma separated) **or an Excel file**, with
a header row:

```text
FID     IID     FloweringTime
Acc001  Acc001  52.3
Acc002  Acc002  NA
Acc003  Acc003  61.0
```

- `IID` is the sample name. It must be **exactly** the name used in the
  genotype files (same spelling, same capital letters).
- `FID` is a family ID. Plant panels have none, so repeat the sample name.
  You may also leave the `FID` column out and give only `IID` and the trait.
- A missing value: leave the cell empty or write `NA`.

!!! warning "Do not use -9 for missing values here"
    Some programs use `-9` to mean "missing". In this table, `-9` is read as a
    real measurement and would distort the results. Use `NA` or an empty cell.

One trait per file for `gwas`. For many traits at once, put them all in one
table and use [`batch-gwas`](#many-traits-at-once).

The **covariate table** has the same layout: `FID`, `IID`, then one column
per covariate. Text columns (e.g. `Location`) should be coded as numbers.

## Run a GWAS

```bash
plantomicsgwas gwas --bed plink/cohort --pheno pheno.txt --algo FaST-LMM --out results/gwas
```

That is a complete, sensible analysis for most plant panels. The rest of this
page explains the choices you can make.

## Choosing a method (`--algo`)

Plant panels are made of related accessions and subpopulations. If this
structure is ignored, many markers look associated only because they differ
between subpopulations (false positives). The methods differ in how they deal with it.

| Method | In plain words | Use it when |
|---|---|---|
| **`FaST-LMM`** (recommended) | Mixed linear model: corrects for relatedness between all pairs of accessions with a kinship matrix | **Default choice** for diversity panels, breeding lines and most plant studies |
| `FarmCPU` | Alternates between a model with the strongest markers as covariates and a kinship model; often finds more signals for traits controlled by a few large genes | As a second method next to FaST-LMM, to confirm or add signals |
| `GLM-PLINK2` | Fast linear model in PLINK 2, corrected with principal components only (no kinship) | Very large panels, or a quick first look. Less strict on relatedness. |
| `Linear regression` | The same idea as GLM, run inside PlantOmicsGWAS | Quick first look on small data |
| `SAIGE` | Mixed model for very large or case/control data | Only if SAIGE is installed separately (it is not part of the standard installation) |
| `RandomForest`, `XGBoost`, `Ridge` | Machine-learning models that rank markers by importance | Exploration. They give **importance scores, not p-values**, so no significance threshold, QQ plot or loci. |

!!! tip "Not sure?"
    Use `FaST-LMM`. If you want a second opinion, run `FarmCPU` as well and
    compare the two Manhattan plots.

## Correcting for population structure

Two tools are available. You usually need only the default.

Kinship matrix (FaST-LMM)
:   A table of how related every pair of accessions is, computed from the
    genotypes. By default it is computed for you with the VanRaden (2008)
    method and saved as `kinship_vanraden.npy` next to the results.

    `--kinship-method loco` instead makes one matrix per chromosome, leaving
    out the chromosome being tested ("leave one chromosome out"). This can
    give slightly more power for strong signals; the default is fine for most studies.

    To reuse one matrix for many traits, compute it once with
    `plantomicsgwas kinship --bed plink/cohort --out kin/cohort.npy`
    and pass it with `--kinship kin/cohort.npy`.

Principal components (`--pcs`)
:   Summaries of the main genetic groups in the panel, added as covariates.
    Defaults: 3 for `GLM-PLINK2`, `Linear regression` and `SAIGE`; 0 for
    `FaST-LMM`, because the kinship matrix already accounts for structure.
    For a panel with strong subpopulations, `--pcs 3` together with FaST-LMM
    is a common choice.

## Reading the results

The output folder contains:

| File | What it shows |
|---|---|
| `gwas_results.csv` | One row per marker: name, chromosome, position and p-value (or importance score for machine-learning methods). Opens in Excel. |
| `manhatten_plot.png` | Manhattan plot: chromosomes along the bottom, −log10(p) upwards. Peaks above the line are significant. |
| `qq_plot.png` | QQ plot: observed against expected p-values |

At the end of the run, a short summary is printed, including **`lambda_gc`**.

How to read them:

Significance lines
:   The Manhattan plot shows two Bonferroni lines: 0.05 / number of markers
    (strict) and 1 / number of markers (suggestive). Bonferroni is
    conservative, so markers just under the line can still be worth a look.

QQ plot and lambda
:   Most points should follow the diagonal, with only the top few rising
    above it. `lambda_gc` summarises this: **close to 1.0** (roughly 0.95–1.10)
    is good. Clearly above 1 means many false positives from structure or
    relatedness: add principal components or use FaST-LMM. Clearly below 1
    usually means a small panel or an over-corrected model.

A peak, not a dot
:   A real signal is usually a tower of several nearby markers, because
    neighbouring markers are inherited together. A single isolated dot is
    more often noise.

## From peaks to candidate genes

Add a gene annotation file to group significant markers into loci and list the
genes in each one:

```bash
plantomicsgwas gwas --bed plink/cohort --pheno pheno.txt --algo FaST-LMM \
    --gtf genes.gff3 --out results/gwas
```

This adds `gwas_loci.csv` and `gwas_locus_genes.csv`. How loci are defined and
how to adjust them: [Loci and candidate genes](loci-genes.md).

## Many traits at once

Put all traits in one table (`FID`, `IID`, `Trait1`, `Trait2`, …) and run:

```bash
plantomicsgwas batch-gwas --bed plink/cohort --pheno traits.txt --algo FaST-LMM --out results/batch
```

Each trait gets its own results and plots. The kinship matrix and principal
components are computed once and shared, which saves time.

## Other options

| Option | Use it when |
|---|---|
| `--cov covariates.txt` | You have other factors to correct for (location, year, block) |
| `--region chr5` or `--region 5:1000000-2000000` | You want a zoomed plot of one chromosome or region (also saves `gwas_region.csv`) |
| `--no-plots` | You only need the table (faster for many runs) |
| `--gb-goal 4` | The computer runs out of memory: genotypes are read in blocks of about this many GB |
| `--title-suffix "2025 field"` | You want extra text in the plot titles |

To redraw the plots later from a results table:
`plantomicsgwas gwas-plot --gwas-csv results/gwas/gwas_results.csv --out results/plots`.

## Common questions

How many accessions do I need?
:   There is no fixed rule, but below about 100 accessions only large-effect
    loci can be found. More accessions give more power than more markers.

Nothing is significant. Is something wrong?
:   Not necessarily. The trait may be controlled by many small-effect genes, or
    the panel may be small. Check that the QQ plot looks sensible and that
    sample names matched between the phenotype and genotype files. For
    traits like this, [genomic prediction](prediction.md) is often more useful
    than GWAS.

Everything is significant.
:   Look at `lambda_gc`. A high value means structure is not corrected: use
    FaST-LMM, add `--pcs 3`, and check that the phenotype has no extreme
    outliers or wrongly coded missing values.

Should I transform my trait?
:   Strongly skewed traits (e.g. disease counts) often behave better after a
    log transformation. Do it in your spreadsheet before the analysis.