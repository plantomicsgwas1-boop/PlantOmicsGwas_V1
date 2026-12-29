#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) Ye-Lab (PKU-IAAS)
#
# Benchmark tool 4: rMVP (MLM and FarmCPU). Import, MLM and FarmCPU are timed separately.
# Optional: TRAITS="..." selects traits (default "FT10 FT16").
# Usage: bash benchmark/06_rmvp.sh <bench_dir> [threads]
set -euo pipefail

BENCH=$(cd "${1:?usage: 06_rmvp.sh <bench_dir> [threads]}" && pwd)
THREADS=${2:-8}
HERE=$(cd "$(dirname "$0")" && pwd)
Rscript -e 'cat("rMVP", as.character(packageVersion("rMVP")), "\n")' > "$BENCH/version_rmvp.txt"

for TRAIT in ${TRAITS:-FT10 FT16}; do
  R="$BENCH/results/rmvp/$TRAIT"
  mkdir -p "$R"
  for STEP in ${RMVP_STEPS:-import mlm farmcpu}; do
    python "$HERE/run_timed.py" --tool rmvp --trait "$TRAIT" --out "$R/run_$STEP.json" --log "$R/run_$STEP.log" -- \
      Rscript "$HERE/06_rmvp.R" "$BENCH" "$TRAIT" "$STEP" "$THREADS"
  done
  for STEP in ${RMVP_STEPS:-import mlm farmcpu}; do
    case $STEP in mlm) MODEL="MLM+3PC" ;; farmcpu) MODEL="FarmCPU+3PC" ;; *) continue ;; esac
    python "$HERE/summarize_gwas.py" --input "$R/$STEP.tsv" --sep $'\t' --controls "$BENCH/control_genes.tsv" \
      --tool rmvp --model "$MODEL" --trait "$TRAIT" --out "$R/gwas_$STEP"
  done
done