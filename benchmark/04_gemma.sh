#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) Ye-Lab (PKU-IAAS)
#
# Benchmark tool 2: GEMMA, univariate linear mixed model (Wald test)
# with a centred relatedness matrix (-gk 1) and the 3 shared PCs as covariates.
# Kinship and association are timed separately (run_kinship.json, run.json).
# Usage: bash benchmark/04_gemma.sh <bench_dir> [threads]
set -euo pipefail

BENCH=$(cd "${1:?usage: 04_gemma.sh <bench_dir> [threads]}" && pwd)
THREADS=${2:-8}
HERE=$(cd "$(dirname "$0")" && pwd)
export OPENBLAS_NUM_THREADS=$THREADS OMP_NUM_THREADS=$THREADS MKL_NUM_THREADS=$THREADS
{ gemma -h 2>&1 || true; } | head -1 > "$BENCH/version_gemma.txt" || true

for TRAIT in FT10 FT16; do
  D="$BENCH/$TRAIT"
  R="$BENCH/results/gemma/$TRAIT"
  mkdir -p "$R"
  # covariates: intercept + 3 PCs, rows in .fam order
  awk 'NR>1{print 1, $3, $4, $5}' "$D/pcs.eigenvec" > "$R/covar.txt"
  cd "$R"
  python "$HERE/run_timed.py" --tool gemma --trait "$TRAIT" --out run_kinship.json --log run_kinship.log -- \
    gemma -bfile "$D/geno" -gk 1 -outdir . -o kin
  python "$HERE/run_timed.py" --tool gemma --trait "$TRAIT" --out run.json --log run.log -- \
    gemma -bfile "$D/geno" -k kin.cXX.txt -c covar.txt -lmm 1 -outdir . -o lmm
  python "$HERE/summarize_gwas.py" --input lmm.assoc.txt --chr chr --pos ps --p p_wald --sep $'\t' \
    --controls "$BENCH/control_genes.tsv" --tool gemma --model "LMM+3PC" --trait "$TRAIT" --out gwas
  grep -m2 -E "REMLE estimate for vg|pve estimate" lmm.log.txt || true
done