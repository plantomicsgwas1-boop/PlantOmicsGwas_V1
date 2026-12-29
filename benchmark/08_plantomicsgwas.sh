#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) Ye-Lab (PKU-IAAS)
#
# Benchmark tool 6: PlantOmicsGWAS (this work), run through its command line
# with the same inputs and the same 3 shared PCs as the other tools (--cov, --pcs 0):
#   fastlmm            FaST-LMM, default kinship (leave-one-chromosome-out)
#   fastlmm_vanraden   FaST-LMM, one genome-wide VanRaden kinship (as GEMMA/rMVP/GAPIT)
#   farmcpu            FarmCPU
#   linear             linear regression (as PLINK 2 GLM)
# Plots are switched off, as for the other tools. Each model is timed separately.
#
# Optional: TRAITS="..." selects traits (default "FT10 FT16").
# Usage: bash benchmark/08_plantomicsgwas.sh <bench_dir> [plantomicsgwas_command]
#   The second argument is the plantomicsgwas executable of the environment where
#   the package is installed, e.g. ~/miniforge3/envs/plantomicsgwas/bin/plantomicsgwas
set -euo pipefail

BENCH=$(cd "${1:?usage: 08_plantomicsgwas.sh <bench_dir> [plantomicsgwas_command]}" && pwd)
POG=${2:-plantomicsgwas}
HERE=$(cd "$(dirname "$0")" && pwd)
{ "$POG" --version 2>&1 || true; } | head -1 > "$BENCH/version_plantomicsgwas.txt" || true

for TRAIT in ${TRAITS:-FT10 FT16}; do
  D="$BENCH/$TRAIT"
  R="$BENCH/results/plantomicsgwas/$TRAIT"
  mkdir -p "$R"
  awk 'NR>1{print $1, $2, $3}' "$D/pheno.txt" > "$R/pheno.txt"            # FID IID value, no header
  awk 'NR>1{print $1, $2, $3, $4, $5}' "$D/pcs.eigenvec" > "$R/covar.txt"  # FID IID PC1 PC2 PC3

  for STEP in ${POG_STEPS:-fastlmm fastlmm_vanraden farmcpu linear}; do
    case $STEP in
      fastlmm)          ALGO="FaST-LMM";          EXTRA=();                             MODEL="FaST-LMM(LOCO)+3PC" ;;
      fastlmm_vanraden) ALGO="FaST-LMM";          EXTRA=(--kinship-method vanraden);    MODEL="FaST-LMM(VanRaden)+3PC" ;;
      farmcpu)          ALGO="FarmCPU";           EXTRA=();                             MODEL="FarmCPU+3PC" ;;
      linear)           ALGO="Linear regression"; EXTRA=();                             MODEL="GLM+3PC" ;;
    esac
    python "$HERE/run_timed.py" --tool plantomicsgwas --trait "$TRAIT" --out "$R/run_$STEP.json" --log "$R/run_$STEP.log" -- \
      "$POG" gwas --bed "$D/geno" --pheno "$R/pheno.txt" --cov "$R/covar.txt" --pcs 0 \
        --algo "$ALGO" "${EXTRA[@]}" --out "$R/$STEP" --no-plots
    python "$HERE/summarize_gwas.py" --input "$R/$STEP/gwas_results.csv" --sep , \
      --chr Chr --pos ChrPos --p PValue --controls "$BENCH/control_genes.tsv" \
      --tool plantomicsgwas --model "$MODEL" --trait "$TRAIT" --out "$R/gwas_$STEP"
  done
done