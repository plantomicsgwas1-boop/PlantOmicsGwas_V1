# PlantOmicsGWAS

**From raw reads to association loci, candidate genes and genomic prediction for plant populations, on Linux workstations and HPC clusters.**

[![PyPI](https://img.shields.io/pypi/v/plantomicsgwas)](https://pypi.org/project/PlantOmicsGwas/)
[![Python](https://img.shields.io/badge/python-3.10%20%7C%203.11%20%7C%203.12-blue)](https://pypi.org/project/PlantOmicsGwas/)
[![Tests](https://github.com/plantomicsgwas1-boop/PlantOmicsGwas_V1/actions/workflows/tests.yml/badge.svg)](https://github.com/plantomicsgwas1-boop/PlantOmicsGwas_V1/actions/workflows/tests.yml)
[![License: GPL-3.0-or-later](https://img.shields.io/badge/license-GPL--3.0--or--later-blue)](https://github.com/plantomicsgwas1-boop/PlantOmicsGwas_V1/blob/master/LICENSE)
[![Documentation](https://img.shields.io/badge/docs-online-brightgreen)](https://plantomicsgwas1-boop.github.io/PlantOmicsGwas_V1/)

PlantOmicsGWAS is a Python package that runs a complete plant GWAS study with one tool: read quality control, alignment, joint variant calling, VCF filtering, population structure, association, loci and candidate genes, and genomic prediction. A pangenome module analyses graph-derived variants (SNPs, indels and structural variants) and gene presence/absence in one model. The same analysis engine is used from a command line, a graphical interface and a Compute Engine that runs YAML workflows locally or on SLURM, PBS and LSF.

📖 **Full documentation: <https://plantomicsgwas1-boop.github.io/PlantOmicsGwas_V1/>**

---

## Features

- **Reads to VCF** – reference indexing, FASTQ QC, alignment (Bowtie 2 or minimap2), BAM processing and joint multi-sample calling with bcftools; genotype-level depth and quality filtering.
- **Association** – linear regression, FaST-LMM mixed model (VanRaden kinship by default, leave-one-chromosome-out as an option), FarmCPU, PLINK 2 GLM, SAIGE, and Firth regression for binary traits; principal components as covariates.
- **Loci and genes** – LD clumping of hits into loci and candidate genes from a GTF/GFF annotation; Manhattan and QQ plots.
- **Genomic prediction** – GBLUP with REML variance components (default), ridge regression, Random Forest and XGBoost, with repeated cross-validation.
- **Pangenome** – allele-level coding of graph-derived VCFs, joint tests of all alleles of a site, gene presence/absence from OrthoFinder orthogroups, and a joint SNP + indel + SV + gene-PAV mixed model; dosages up to the ploidy for polyploids.
- **Reproducible** – one conda environment with every external program, Docker and Apptainer images, and 182 automated tests run on Python 3.10–3.12.
- **HPC-ready** – one YAML file describes the whole workflow; the Compute Engine writes and submits SLURM, PBS or LSF jobs.

Benchmarked against PLINK 2, GEMMA, TASSEL, rMVP and GAPIT on the *Arabidopsis* 1001 Genomes data: the mixed model gives the same p-values as GEMMA, rMVP and TASSEL (r > 0.9999) and is among the fastest and least memory-demanding tools ([benchmark](https://plantomicsgwas1-boop.github.io/PlantOmicsGwas_V1/benchmark/)).

## Installation

Linux (workstation or HPC account, no administrator rights needed):

```bash
pip install plantomicsgwas
plantomicsgwas-setup-env          # conda environment with all external tools, then an activated shell
```

Alternatives: a conda environment file, Docker or Apptainer images, and manual installation are described in the [installation guide](https://plantomicsgwas1-boop.github.io/PlantOmicsGwas_V1/installation/).

## Quick start

```bash
# single-trait GWAS on PLINK files with the default mixed model
plantomicsgwas gwas --bed data --pheno pheno.txt --algo FaST-LMM --out results/

# clump hits into loci and list candidate genes
plantomicsgwas peaks --gwas-csv results/gwas_results.csv --bed data --gtf genes.gff3 --out loci/trait1

# a complete workflow from reads, locally or on a cluster
plantomicsgwas-compute run    --config config.yaml
plantomicsgwas-compute submit --config config.yaml

# graphical interface
plantomicsgwas-gui
```

A complete example from simulated reads to GWAS and prediction is in [`examples/e2e`](https://github.com/plantomicsgwas1-boop/PlantOmicsGwas_V1/tree/master/examples/e2e) and walked through in the [quick start](https://plantomicsgwas1-boop.github.io/PlantOmicsGwas_V1/quickstart/).

## Documentation

| | |
|---|---|
| [Installation](https://plantomicsgwas1-boop.github.io/PlantOmicsGwas_V1/installation/) | pip, conda, containers, HPC accounts |
| [Quick start](https://plantomicsgwas1-boop.github.io/PlantOmicsGwas_V1/quickstart/) | reads to GWAS in one workflow |
| [User guide](https://plantomicsgwas1-boop.github.io/PlantOmicsGwas_V1/guide/reads-to-vcf/) | every analysis step, the GUI and HPC use |
| [Reference](https://plantomicsgwas1-boop.github.io/PlantOmicsGwas_V1/reference/cli/) | command line, YAML configuration, output files |
| [Benchmark](https://plantomicsgwas1-boop.github.io/PlantOmicsGwas_V1/benchmark/) | reproducing the comparison with other tools |
| [Troubleshooting](https://plantomicsgwas1-boop.github.io/PlantOmicsGwas_V1/troubleshooting/) | common problems |

## Citation

If you use PlantOmicsGWAS, please cite:

> Khan, F. S., A. Yassin, et al. PlantOmicsGWAS: an end-to-end, reproducible framework for plant genome-wide association and genomic prediction using linear and pan-genome references. *bioRxiv* <https://doi.org/10.64898/2026.08.16.745120>

BibTeX and the archived software release are listed on the [citation page](https://plantomicsgwas1-boop.github.io/PlantOmicsGwas_V1/citation/).

## Authors and contact

Developed by **Ahmed Yassin** and **Falak Sher Khan**, in collaboration with Ye-Lab, Peking University Institute of Advanced Agricultural Sciences (PKU-IAAS).
Questions and bug reports: [GitHub issues](https://github.com/plantomicsgwas1-boop/PlantOmicsGwas_V1/issues) · ahmedyassin300@outlook.com · falakmahmand@gmail.com

## License

GNU General Public License v3.0 or later ([LICENSE](https://github.com/plantomicsgwas1-boop/PlantOmicsGwas_V1/blob/master/LICENSE)).