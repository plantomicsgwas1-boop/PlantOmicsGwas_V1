#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) Ye-Lab (PKU-IAAS)
#
# Benchmark tool 1: PLINK 2, linear regression (GLM) with the 3 shared PCs.
# Optional: TRAITS="..." selects traits (default "FT10 FT16").
# Usage: bash benchmark/03_plink2.sh <bench_dir> [threads]
set -euo pipefail

BENCH=${1:?usage: 03_plink2.sh <bench_dir> [threads]}
THREADS=${2:-8}
HERE=$(cd "$(dirname "$0")" && pwd)
{ plink2 --version || true; } | head -1 > "$BENCH/version_plink2.txt" || true

for TRAIT in ${TRAITS:-FT10 FT16}; do
  D="$BENCH/$TRAIT"
  R="$BENCH/results/plink2/$TRAIT"
  mkdir -p "$R"
  python "$HERE/run_timed.py" --tool plink2 --trait "$TRAIT" --out "$R/run.json" --log "$R/run.log" -- \
    plink2 --bfile "$D/geno" --pheno "$D/pheno.txt" --pheno-name "$TRAIT" \
           --covar "$D/pcs.eigenvec" --covar-variance-standardize \
           --glm hide-covar --threads "$THREADS" --out "$R/glm"
  python "$HERE/summarize_gwas.py" --input "$R/glm.$TRAIT.glm.linear" \
    --chr '#CHROM' --pos POS --p P --sep $'\t' --controls "$BENCH/control_genes.tsv" \
    --tool plink2 --model "GLM+3PC" --trait "$TRAIT" --out "$R/gwas"
done