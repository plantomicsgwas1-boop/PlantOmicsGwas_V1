# Benchmark

Before trusting a new tool, you want to know two things: **does it give the
same answers as the tools you know**, and **is it practical** on your
computer? This page summarises the benchmark of PlantOmicsGWAS 1.3.0 against
five widely used programs. Full details are in the
[manuscript](citation.md) and every step can be repeated with the scripts in
the repository's `benchmark/` folder.

## In short

- **Same results as established tools.** The PlantOmicsGWAS mixed model gave
  the same p-values as GEMMA, TASSEL and rMVP (correlation r = 0.99999 over
  359,607 SNPs) and the same lead marker at the known flowering gene *FLC*.
  Its linear regression reproduced PLINK 2 exactly.
- **Fast and light.** A mixed-model GWAS of 1,003 accessions and 359,607 SNPs
  took 1.5 minutes and 0.7 GB of memory on a laptop.
- **Well-behaved on simulated traits.** As much power as rMVP, and no false
  positives when there was nothing to find. Its FarmCPU had fewer false
  positives than the other FarmCPU versions.
- **Accurate prediction.** GBLUP predicted flowering time with r ≈ 0.81–0.82.

## What was compared

| | |
|---|---|
| Data | *Arabidopsis thaliana* 1001 Genomes; flowering time at 10 °C and 16 °C (FT10, FT16), 1,003 and 970 accessions |
| Known genes | *FLC* and *FRI*, established causes of flowering-time variation, used as a check |
| Markers | Full panel 359,607 SNPs; reduced panel 101,712 SNPs |
| Tools | PLINK 2.0.0-a.7LM, GEMMA 0.98.5, TASSEL 5.2.89, rMVP 1.4.6, GAPIT 4.1.0, PlantOmicsGWAS 1.3.0 |
| Fair setup | All tools received the same genotypes, phenotypes and three principal components; each computed its own kinship and ran through its own interface |
| Computer | Laptop, Ubuntu 24.04, 12 threads, 15 GB memory |

## 1. Real data: flowering time

Full panel, 359,607 SNPs. λGC and *FLC* rank are given as FT10 / FT16; time
and memory are for FT10.

| Tool and model | λGC | Markers below Bonferroni | *FLC* rank | Time | Peak memory |
|---|---|---|---|---|---|
| PLINK 2, GLM | 4.46 / 4.19 | 6,230 / 5,054 | 48 / 24 | 0.7 s | 74 MB |
| PlantOmicsGWAS, linear regression | 4.46 / 4.19 | 6,230 / 5,054 | 48 / 24 | 19 s | 635 MB |
| GEMMA, LMM | 0.975 / 0.982 | 5 / 2 | 75 / 26 | 10.9 min | 530 MB |
| TASSEL, MLM | 0.974 / 0.981 | 2 / 0 | 75 / 27 | 2 h 12 min | 6.1 GB |
| rMVP, MLM | 0.974 / 0.981 | 2 / 0 | 75 / 27 | 1.3 min | 0.9 GB |
| **PlantOmicsGWAS, FaST-LMM (VanRaden)** | **0.973 / 0.981** | **3 / 0** | **75 / 27** | **1.5 min** | **675 MB** |
| PlantOmicsGWAS, FaST-LMM (LOCO) | 1.107 / 1.114 | 58 / 23 | 55 / 16 | 3.1 min | 474 MB |
| rMVP, FarmCPU | 1.19 / 1.22 | 14 / 13 | 15 / 2,371 | 28 s | 1.0 GB |
| PlantOmicsGWAS, FarmCPU | 1.03 / 1.01 | 8 / 7 | 3 / 1,272 | 2.1 min | 516 MB |

GAPIT needed an estimated 12–13 GB for the full panel and was compared on the
reduced panel, where it agreed with the other mixed models.

**How to read this table.** The GLM rows (PLINK 2 and PlantOmicsGWAS linear
regression) show what happens when population structure is corrected with
principal components only: λGC above 4 and thousands of "significant" markers,
almost all false. All mixed models bring λGC to about 1 and agree on *FLC*.
This is why a mixed model is the [recommended GWAS method](guide/gwas.md#choosing-a-method-algo).

## 2. Simulated traits: power and false positives

Real data cannot tell how many true loci a tool misses. So 60 traits were
simulated on the real genotypes, with known causal loci (QTL):

- **S1:** 10 QTL plus a polygenic background
- **S2:** 50 smaller QTL
- **S3:** polygenic background only. *Any* significant locus is a false positive.

| Tool and model | S1 power | S1 false loci | S2 power | S3 false loci | S3 runs with a false locus |
|---|---|---|---|---|---|
| PLINK 2 / PlantOmicsGWAS, GLM | 0.50 | 52.6 | 0.171 | 64.6 | 100 % |
| rMVP, MLM | 0.385 | 0.65 | 0.039 | 0 | 0 % |
| **PlantOmicsGWAS, FaST-LMM (VanRaden)** | **0.400** | **0.65** | **0.041** | **0** | **0 %** |
| PlantOmicsGWAS, FaST-LMM (LOCO) | 0.420 | 1.85 | 0.052 | 0.25 | 20 % |
| rMVP, FarmCPU | 0.470 | 4.80 | 0.089 | 7.15 | 100 % |
| GAPIT, FarmCPU | 0.455 | 3.05 | 0.068 | 4.05 | 100 % |
| PlantOmicsGWAS, FarmCPU | 0.455 | 2.50 | 0.072 | 4.60 | 100 % |

Power is the share of simulated QTL found; false loci are significant loci away
from any QTL (means over 20 replicates).

What this means for you:

- The default mixed model (VanRaden kinship) is **safe**: as much power as
  rMVP, and no false positives when there is nothing to find.
- **LOCO** finds slightly more true loci but also more false ones. That is
  why VanRaden is the default and LOCO an option.
- **FarmCPU** finds more QTL, but every FarmCPU version reported false loci
  in purely polygenic traits. Use it as a second method next to the mixed
  model, not alone.

## 3. Genomic prediction

Five-fold cross-validation repeated five times, the same folds for every model,
30,634 LD-pruned SNPs. Pearson's r (s.d. over repeats):

| Model | FT10 | FT16 |
|---|---|---|
| **GBLUP** | **0.810 (0.003)** | **0.819 (0.002)** |
| Ridge regression | 0.805 (0.003) | 0.815 (0.002) |
| XGBoost | 0.780 (0.004) | 0.784 (0.002) |
| Random Forest | 0.757 (0.004) | 0.763 (0.003) |

GBLUP was the most accurate and took about 1 second per fold, against about 2
minutes for Random Forest. For polygenic traits with high heritability, linear
models are the better choice; see [Genomic prediction](guide/prediction.md#choosing-a-model-model).

## 4. Pangenome case study: grapevine

A graph-derived VCF of 120 *Vitis* and *Muscadinia* accessions (118,247 sites,
all structural variants: 122,547 alleles) was analysed for stomatal density
(95 accessions with data).

| Panel | λGC | Alleles above Bonferroni | Smallest p |
|---|---|---|---|
| All 95 accessions | 0.88 | 25 | 4.2 × 10⁻¹² |
| Without the 4 *Muscadinia* accessions (91) | 1.03 | 0 | 6.7 × 10⁻⁵ |

GEMMA gave the same picture (λ 0.84 with 100 hits, then λ 1.05 with none).

**The lesson.** The four *V. rotundifolia* (*Muscadinia*) accessions are a
divergent group with about twice the stomatal density of the others. With
them, 25 structural variants looked associated; without them, none did. The
"loci" reflected the divergence of that group, not genetic control of the
trait. This is why the [pangenome guide](guide/pangenome.md#things-to-watch)
recommends always repeating an analysis without divergent accessions.

The whole analysis of 122,547 alleles took about 25 minutes on the same laptop.

## Download the data

The inputs and results of this benchmark are archived on Zenodo:
<https://doi.org/10.5281/zenodo.25842808> (one 169 MB archive). It contains
the genotype panels, phenotypes and principal components given to every tool,
the result of every tool for every marker with its run time and memory, the 60
simulated traits with their causal loci, the prediction results and the grape
results. A `README.md` inside the archive explains every file.

The grape genotypes and phenotypes are on Figshare:
<https://doi.org/10.6084/m9.figshare.32599641>.

## Repeat the benchmark

Every step is a script in the repository's `benchmark/` folder, with the exact
commands, tool versions and random seeds:

| Script | Step |
|---|---|
| `01_prepare_data.py`, `02_common_inputs.sh` | Prepare the common genotypes, phenotypes and principal components |
| `03_plink2.sh` … `08_plantomicsgwas.sh` | One script per tool |
| `09_simulate.py` | Simulated traits |
| `10_prediction.py` | Genomic prediction |
| `11_figures.py` | Figures |
| `12_vitis.py`, `13_vitis_figure.py` | Grapevine case study |
| `run_timed.py`, `summarize_gwas.py` | Time and memory measurement; summary of results |
| `14_collect_data.sh` | Collect inputs and results into one folder for archiving |