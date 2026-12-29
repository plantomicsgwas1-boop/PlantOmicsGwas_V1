#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) Ye-Lab (PKU-IAAS)
#
# Benchmark tool 3: TASSEL 5, mixed linear model (MLM) with a Centered_IBS
# kinship matrix, the 3 shared PCs as covariates, no compression and P3D
# variance components (TASSEL's standard MLM).
# TASSEL does not read binary PLINK files, so the genotypes are first exported
# to VCF with PLINK 2 (not timed). Kinship and association are timed separately.
# Optional: TRAITS="..." selects traits (default "FT10 FT16").
# Usage: bash benchmark/05_tassel.sh <bench_dir> [java_max_memory]   (e.g. 10g)
set -euo pipefail

BENCH=$(cd "${1:?usage: 05_tassel.sh <bench_dir> [java_max_memory]}" && pwd)
XMX=${2:-10g}
HERE=$(cd "$(dirname "$0")" && pwd)
{ run_pipeline.pl -version 2>&1 || true; } | grep -m1 "Tassel Version" > "$BENCH/version_tassel.txt" || true

for TRAIT in ${TRAITS:-FT10 FT16}; do
  D="$BENCH/$TRAIT"
  R="$BENCH/results/tassel/$TRAIT"
  mkdir -p "$R"
  cd "$R"
  [ -s geno.vcf ] || plink2 --bfile "$D/geno" --export vcf-4.2 id-paste=iid --out geno --silent

  { printf '<Phenotype>\ntaxa\tdata\nTaxa\t%s\n' "$TRAIT"
    awk 'NR>1{print $2"\t"$3}' "$D/pheno.txt"; } > pheno_tassel.txt
  { printf '<Phenotype>\ntaxa\tcovariate\tcovariate\tcovariate\nTaxa\tPC1\tPC2\tPC3\n'
    awk 'NR>1{print $2"\t"$3"\t"$4"\t"$5}' "$D/pcs.eigenvec"; } > covar_tassel.txt

  python "$HERE/run_timed.py" --tool tassel --trait "$TRAIT" --out run_kinship.json --log run_kinship.log -- \
    run_pipeline.pl -Xmx"$XMX" -importGuess geno.vcf \
      -KinshipPlugin -method Centered_IBS -endPlugin -export kinship.txt -exportType SqrMatrix

  python "$HERE/run_timed.py" --tool tassel --trait "$TRAIT" --out run.json --log run.log -- \
    run_pipeline.pl -Xmx"$XMX" \
      -fork1 -vcf geno.vcf -fork2 -r pheno_tassel.txt -fork3 -r covar_tassel.txt -fork4 -k kinship.txt \
      -combine5 -input1 -input2 -input3 -intersect \
      -combine6 -input5 -input4 -mlm -mlmVarCompEst P3D -mlmCompressionLevel None \
      -export mlm -runfork1 -runfork2 -runfork3 -runfork4

  STATS=$(grep -l -m1 -P '^Trait\tMarker\tChr\tPos' mlm*.txt | head -1)
  awk -F'\t' 'NR==1 || $2!="None"' "$STATS" > mlm_stats.tsv
  python "$HERE/summarize_gwas.py" --input mlm_stats.tsv --chr Chr --pos Pos --p p --sep $'\t' \
    --controls "$BENCH/control_genes.tsv" --tool tassel --model "MLM+3PC" --trait "$TRAIT" --out gwas
done