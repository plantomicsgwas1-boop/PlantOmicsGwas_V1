# Genomic prediction

Genomic prediction estimates the **breeding value** of an accession from its
genotypes alone. You measure the trait on part of your material (the training
set); the model learns from it and predicts the rest, including lines you have
genotyped but not yet grown.

GWAS and genomic prediction answer different questions:

| | GWAS | Genomic prediction |
|---|---|---|
| Question | *Where* in the genome are the genes for this trait? | *How good* will this line be? |
| Works best for | Traits controlled by a few genes with large effects | Traits controlled by many small-effect genes (yield, most quality traits) |
| Result | Loci and candidate genes | A predicted value for every line, and an estimate of how accurate it is |

## What you need

The same files as for [GWAS](gwas.md):

| File | What it is |
|---|---|
| Genotypes | The PLINK files from [VCF quality control](vcf-qc.md), e.g. `plink/cohort` |
| Phenotypes | One trait per file, same layout as for GWAS. Lines without a measurement get `NA`, `-9` or an empty cell. |

## Run it

```bash
plantomicsgwas predict --bed plink/cohort --pheno pheno.txt --model GBLUP --out results/gp
```

## Choosing a model (`--model`)

| Model | In plain words | Use it when |
|---|---|---|
| **`GBLUP`** (recommended) | The standard breeding model: lines that share more DNA are expected to perform more alike. The amount of shrinkage is estimated from your data. | **Default choice.** Well understood, fast, and accepted by reviewers and breeders. |
| `LMM` | The same kind of mixed model, fitted with FaST-LMM | As an alternative to GBLUP; results are usually very close |
| `Ridge` | Every marker gets a small effect; you set the amount of shrinkage yourself (`--alpha`) | When you want to control the penalty. Otherwise use GBLUP, which estimates it. |
| `RandomForest` | Many decision trees that can capture interactions between markers | Exploration; sometimes better for traits with strong gene × gene interaction |
| `XGBoost` | Boosted decision trees, with automatic tuning on a held-out part of the data | Exploration on larger panels; slower |

!!! tip "Not sure?"
    Use `GBLUP`. Machine-learning models rarely beat it for typical plant
    traits, and they are harder to explain.

## How accuracy is measured (cross-validation)

A model always fits the data it was trained on well, so accuracy has to be
measured on lines the model has **not seen**. The tool does this for you:

1. The phenotyped lines are split into groups ("folds").
2. Each group in turn is hidden; the model is trained on the others and
   predicts the hidden group.
3. The whole procedure is repeated with new random splits, and the results
   are averaged.

Two options control it:

| Option | Default | Meaning |
|---|---|---|
| `--test-size` | `0.3` | Share of lines hidden each time. `0.3` gives 3 folds, `0.2` gives 5 folds, `0.1` gives 10. |
| `--models` | `5` | How many times the whole split is repeated with new random groups |

5-fold cross-validation repeated 5 times, common in publications, is:

```bash
plantomicsgwas predict --bed plink/cohort --pheno pheno.txt --model GBLUP \
    --test-size 0.2 --models 5 --out results/gp
```

## Reading the results

The output folder contains:

| File | What it shows |
|---|---|
| `gp_predictions.csv` | For every phenotyped line: the measured value and the mean prediction from cross-validation (lines were predicted while hidden) |
| `gp_predictions_metrics.csv` | **Accuracy**, for each repeat and averaged |
| `gp_predictions_final_predictions.csv` | Predictions from a model trained on **all** phenotyped lines, for every line in the genotype files. Use these to **rank and select** lines. |
| `GP_scatter_plot.png` | Predicted against measured values |
| `Bland_Altman_plot.png` | Differences between predicted and measured values, to spot bias |
| `gp_predictions_variance_components.csv`, `gp_predictions_marker_effects.csv` | GBLUP only: the genetic and residual variance, and an effect for every marker |

The main accuracy numbers in the metrics file:

Pearson_r (prediction accuracy)
:   The correlation between predicted and measured values. **This is the number
    usually reported.** 0 = no better than guessing, 1 = perfect. For complex
    traits in plants, values of 0.3–0.7 are common and useful for selection.

R2, RMSE, MAE
:   How large the prediction errors are. RMSE and MAE are in the units of your trait.

Bias, Calibration_Slope
:   Whether predictions are systematically too high or low (bias near 0 is
    good), and whether their spread is right (slope near 1 is good).

## Predicting lines that were not phenotyped

This is the main use in breeding. Keep all lines in the genotype files, and
write `NA` for the lines you have not measured. They are not used for training
or for the accuracy, but they receive a prediction in
`gp_predictions_final_predictions.csv`.

## Other options

| Option | Model | Meaning |
|---|---|---|
| `--alpha` | Ridge | Amount of shrinkage (default 1.0) |
| `--estimators` | RandomForest, XGBoost | Number of trees (default 200) |
| `--max-depth` | XGBoost | Maximum depth of each tree (default 3) |
| `--jobs` | RandomForest, XGBoost | Processor cores to use (`-1` = all) |
| `--out-name` | all | Another name for the results file (default `gp_predictions.csv`) |
| `--no-plots` | all | Skip the plots |

## Common questions

How many lines should be phenotyped?
:   More is better; a training set of a few hundred related lines is a common
    starting point. Accuracy also depends on how closely the training lines are
    related to the lines you want to predict.

My accuracy is low.
:   Accuracy is limited by the heritability of the trait, the size of the
    training set, and its relatedness to the predicted lines. Check that
    phenotypes are clean (no outliers or wrongly coded missing values), and
    consider using adjusted means (BLUEs/BLUPs) from your field trials as the
    phenotype instead of raw plot values.

Should I use all markers, or only the GWAS hits?
:   All markers. Genomic prediction gains its power from many small effects
    spread across the genome.

Do I need to remove related lines?
:   No. Relatedness is what genomic prediction uses.