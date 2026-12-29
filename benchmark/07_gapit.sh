#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) Ye-Lab (PKU-IAAS)
#
# Benchmark tool 5: GAPIT (MLM, FarmCPU, BLINK); each model is timed separately.
# Run on the reduced panel: GAPIT holds the full genotype matrix in memory.
# Optional: TRAITS="..." selects traits (default "FT10 FT16").
# Usage: bash benchmark/07_gapit.sh <bench_dir> [threads]
set -euo pipefail

BENCH=$(cd "${1:?usage: 07_gapit.sh <bench_dir> [threads]}" && pwd)
THREADS=${2:-8}
HERE=$(cd "$(dirname "$0")" && pwd)
export OPENBLAS_NUM_THREADS=$THREADS OMP_NUM_THREADS=$THREADS MKL_NUM_THREADS=$THREADS
Rscript -e 'cat("GAPIT", as.character(packageVersion("GAPIT")), "\n")' > "$BENCH/version_gapit.txt"

for TRAIT in ${TRAITS:-FT10 FT16}; do
  R="$BENCH/results/gapit/$TRAIT"
  mkdir -p "$R"
  for STEP in ${GAPIT_MODELS:-mlm farmcpu blink}; do
    python "$HERE/run_timed.py" --tool gapit --trait "$TRAIT" --out "$R/run_$STEP.json" --log "$R/run_$STEP.log" -- \
      Rscript "$HERE/07_gapit.R" "$BENCH" "$TRAIT" "$STEP"
    MODEL=$(echo "$STEP" | sed 's/mlm/MLM/; s/farmcpu/FarmCPU/; s/blink/BLINK/')
    python "$HERE/summarize_gwas.py" --input "$R/$STEP.tsv" --sep $'\t' --controls "$BENCH/control_genes.tsv" \
      --tool gapit --model "$MODEL+3PC" --trait "$TRAIT" --out "$R/gwas_$STEP"
  done
done