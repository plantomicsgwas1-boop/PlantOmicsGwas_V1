#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) Ye-Lab (PKU-IAAS)
#
# Benchmark step 02: inputs shared by every GWAS tool.
#   - genotype checks (missing rate, allele frequency) with PLINK 2
#   - 3 principal components from LD-pruned SNPs (--indep-pairwise 50 5 0.2),
#     used as the same covariates in every tool
#   - TAIR10 gene annotation, to locate the positive-control genes FLC and FRI
#
# Usage: bash benchmark/02_common_inputs.sh <bench_dir> [threads]
set -euo pipefail

BENCH=${1:?usage: 02_common_inputs.sh <bench_dir> [threads]}
THREADS=${2:-8}
NPC=3
GFF_URL="https://www.arabidopsis.org/download_files/Genes/TAIR10_genome_release/TAIR10_gff3/TAIR10_GFF3_genes.gff"

for TRAIT in FT10 FT16; do
  D="$BENCH/$TRAIT"
  echo "== $TRAIT =="
  plink2 --bfile "$D/geno" --threads "$THREADS" --missing --freq --out "$D/qc" --silent
  plink2 --bfile "$D/geno" --threads "$THREADS" --indep-pairwise 50 5 0.2 --out "$D/prune" --silent
  plink2 --bfile "$D/geno" --threads "$THREADS" --extract "$D/prune.prune.in" \
         --pca "$NPC" --out "$D/pcs" --silent
  echo "  samples:            $(wc -l < "$D/geno.fam")"
  echo "  SNPs:               $(wc -l < "$D/geno.bim")"
  echo "  LD-pruned SNPs:     $(wc -l < "$D/prune.prune.in")"
  echo "  max sample missing: $(awk 'NR>1{if($NF>m)m=$NF}END{print m+0}' "$D/qc.smiss")"
  echo "  min MAF:            $(awk 'NR>1{f=$(NF-1); if(f>0.5)f=1-f; if(m==""||f<m)m=f}END{print m}' "$D/qc.afreq")"
  echo "  PCA eigenvalues:    $(tr '\n' ' ' < "$D/pcs.eigenval")"
done

GFF="$BENCH/TAIR10_GFF3_genes.gff"
is_gff() { [ -s "$1" ] && grep -q -m1 -P '^\S+\t\S+\tgene\t' "$1"; }
if ! is_gff "$GFF"; then
  echo "== downloading TAIR10 annotation =="
  curl -fsSL -o "$GFF" "$GFF_URL" 2>/dev/null || true
  if ! is_gff "$GFF"; then
    # arabidopsis.org may require a login; Ensembl Plants serves the same TAIR10 genes
    ENS="https://ftp.ensemblgenomes.ebi.ac.uk/pub/current/plants/gff3/arabidopsis_thaliana/"
    NAME=$(curl -fsSL "$ENS" | grep -o 'Arabidopsis_thaliana\.TAIR10\.[0-9]*\.gff3\.gz' | head -1)
    echo "   TAIR site unavailable, using Ensembl Plants: $NAME"
    curl -fsSL "$ENS$NAME" | gunzip -c > "$GFF"
  fi
fi
is_gff "$GFF" || { echo "could not obtain the TAIR10 GFF" >&2; exit 1; }
echo "== positive-control genes (TAIR10) =="
awk -F'\t' '$3=="gene" && ($9 ~ /ID=(gene:)?AT5G10140;/ || $9 ~ /ID=(gene:)?AT4G00650;/) {
  id = ($9 ~ /AT5G10140/) ? "AT5G10140" : "AT4G00650"; name = (id=="AT5G10140") ? "FLC" : "FRI";
  chr=$1; sub(/^[Cc]hr/, "", chr);
  print name"\t"id"\tChr"chr"\t"$4"\t"$5"\t"$7 }' "$GFF" | tee "$BENCH/control_genes.tsv"