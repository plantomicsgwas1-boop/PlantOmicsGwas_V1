# Loci and candidate genes

A GWAS gives a p-value for every marker. A real signal usually lights up
**many neighbouring markers**, because markers close together are inherited
together (linkage disequilibrium, LD). This page turns those markers into a
short list of **loci** (one per signal) and the **genes** inside each locus,
the list you take to the literature or the lab.

```mermaid
flowchart LR
    A[(GWAS results<br>one p-value per marker)] --> B[Group significant<br>markers into loci]
    B --> C[(Loci table<br>one row per signal)]
    C --> D[List genes in<br>and near each locus]
    D --> E[(Candidate genes)]
```

## What you need

| File | What it is | Needed? |
|---|---|---|
| GWAS results | `gwas_results.csv` from [GWAS](gwas.md) | Yes |
| Genotypes | The PLINK files used for the GWAS (e.g. `plink/cohort`) | Recommended: used to measure LD between markers |
| Gene annotation | A GFF3 or GTF file for **the same reference genome** (`.gz` is fine) | For the gene list |

!!! warning "Same reference genome"
    The annotation must match the genome version your reads were aligned to
    (for example, the same assembly name and chromosome names). Gene positions
    from another version will point to the wrong genes.

## Two ways to run it

=== "Together with the GWAS (simplest)"

    Add `--gtf` to the GWAS command:

    ```bash
    plantomicsgwas gwas --bed plink/cohort --pheno pheno.txt --algo FaST-LMM \
        --gtf genes.gff3 --out results/gwas
    ```

    Without an annotation, `--peaks` gives the loci only.

=== "Afterwards, from a results table"

    Useful to try other settings without rerunning the GWAS, or for results
    from another program:

    ```bash
    plantomicsgwas peaks --gwas-csv results/gwas/gwas_results.csv \
        --bed plink/cohort --gtf genes.gff3 --out results/loci/flowering
    ```

    `--out` is the beginning of the output file names: this example writes
    `results/loci/flowering_loci.csv` and `results/loci/flowering_locus_genes.csv`.

    For a table from another program, tell the tool which columns hold the
    marker name, chromosome, position and p-value: `--snp-col`, `--chr-col`,
    `--pos-col`, `--p-col`.

## How a locus is formed

1. **Lead marker.** The most significant marker that passes the threshold
   (by default the Bonferroni threshold, 0.05 / number of markers) starts a locus.
2. **Members.** Nearby markers join it if they are also associated
   (p ≤ 0.01), lie within 250 kb of the lead, and are in LD with it (r² ≥ 0.2).
3. **Next locus.** Those markers are set aside, and the next strongest
   remaining marker starts a new locus, until no marker passes the threshold.
4. **Genes.** Every gene that overlaps the locus, or lies within 10 kb of its
   edges, is listed.

Without `--bed`, LD cannot be measured and markers are grouped by distance only.

## The output files

`*_loci.csv`: **one row per locus**

| Column | Meaning |
|---|---|
| `Locus` | Locus name (L1, L2, …), strongest first |
| `LeadSNP`, `Chr`, `LeadPos`, `LeadP` | The lead marker, its position and p-value |
| `NSNPs` | How many markers belong to the locus |
| `Start`, `End` | The span of the locus |
| `Members` | The names of all member markers |
| `LeadInGene` | Whether the lead marker lies inside a gene |
| `NearestGene`, `NearestGeneDistance` | The closest gene to the lead marker and its distance (0 = inside) |
| `NGenes`, `Genes` | How many genes the locus contains and their names |

`*_locus_genes.csv`: **one row per gene**, with the locus it belongs to, its
ID and name, position, strand and distance to the lead marker. Sort it in
Excel or join it with your own gene descriptions.

## Adjusting the settings

The defaults suit most plant panels. Change them when your species or panel needs it:

| Option | Default | Change it when |
|---|---|---|
| `--clump-p1` | Bonferroni (0.05 / markers) | You also want loci from suggestive peaks, e.g. `1e-5` |
| `--clump-p2` | `0.01` | Rarely needed |
| `--clump-r2` | `0.2` | Raise (e.g. `0.5`) to make loci tighter; lower to merge more markers |
| `--clump-kb` | `250` | Match LD in your species: smaller for outcrossing species where LD drops fast (e.g. maize: `50`), larger for selfing species with long LD (e.g. rice, wheat, Arabidopsis: `250`–`500`) |
| `--flank-kb` | `10` | Larger if your locus is narrow but the gene could sit just outside it |

!!! tip "How far does LD reach in my panel?"
    Measure it instead of guessing. The LD decay plot shows the distance at
    which r² drops to background, a good value for `--clump-kb`:

    ```bash
    plantomicsgwas ld-decay --bed plink/cohort --out results/ld/cohort
    ```

    To look at LD around one locus as a heatmap:

    ```bash
    plantomicsgwas ld-heatmap --bed plink/cohort --region 5:1000000-1500000 --out results/ld/locus5
    ```

## Only the nearest gene for every marker

To add the nearest gene to every row of a results table (not only to loci):

```bash
plantomicsgwas annotate --gwas-csv results/gwas/gwas_results.csv --gtf genes.gff3 --window-kb 10
```

This writes `gwas_results_annotated.csv` with the nearest gene and its distance.

## From a gene list to a candidate

The tool lists the genes in each locus; choosing among them is your biological
judgement. Useful questions:

- Is the gene's known function related to the trait (e.g. flowering pathway genes for flowering time)?
- Is the gene expressed in the right tissue and stage?
- Does a variant change the protein, or sit in its promoter?
- Has the same region been reported for this trait in other studies?

A locus with many genes and no obvious candidate is common, especially in
species with long LD. Report the locus and its genes; fine mapping or
expression data can narrow it later.

## Common questions

No loci were found.
:   No marker passed the threshold. Check the Manhattan plot; if there are
    clear but weaker peaks, try `--clump-p1 1e-5` and say so in your methods.

One peak was split into several loci.
:   Increase `--clump-kb` or lower `--clump-r2`.

No genes are listed.
:   Usually the chromosome names in the genotypes and in the annotation do
    not match. Small differences such as `1`, `chr1`, `Chr01` are matched for
    you, but different naming systems are not (for example `1` against an
    accession name such as `NC_003070.9`). Rename the chromosomes in one of
    the files so both use the same names. Also check that the annotation is for
    the same genome version.