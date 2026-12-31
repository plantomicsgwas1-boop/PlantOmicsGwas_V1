#!/usr/bin/env bash
# Collect the benchmark inputs and result tables into one folder for Zenodo.
# Large intermediate files (tool-specific genotype copies, kinship matrices,
# raw tool outputs, the Vitis VCF) are left out; every association result is
# kept as its standardized table (one row per marker).
#
# usage: bash 14_collect_data.sh [full_bench] [reduced_bench] [vitis_dir] [out_dir]
set -euo pipefail

FULL=${1:-$HOME/data/arabidopsis/bench}
RED=${2:-$HOME/data/arabidopsis/bench100k}
VIT=${3:-$HOME/Desktop/final_test}
OUT=${4:-$HOME/Desktop/PlantOmicsGWAS_benchmark_data}

rm -rf "$OUT"
mkdir -p "$OUT"

copy() {  # copy <file> <dest_dir>
  [ -f "$1" ] || return 0
  mkdir -p "$2"
  cp "$1" "$2/"
}

# ---------- 1. Arabidopsis inputs ----------
for pair in "full_359k:$FULL" "reduced_101k:$RED"; do
  name=${pair%%:*}; src=${pair#*:}
  for t in FT10 FT16; do
    d="$OUT/01_arabidopsis_inputs/$name/$t"
    for f in geno.bed geno.bim geno.fam pheno.txt pcs.eigenvec pcs.eigenval pcs.log prune.prune.in prune.log qc.log; do
      copy "$src/$t/$f" "$d"
    done
  done
  for f in control_genes.tsv prepare_summary.json "$src"/version_*.txt; do
    copy "$src/$(basename "$f")" "$OUT/01_arabidopsis_inputs/$name"
  done
done

# ---------- 2. GWAS results (standardized tables, summaries, run time and memory) ----------
for pair in "full_359k:$FULL" "reduced_101k:$RED"; do
  name=${pair%%:*}; src=${pair#*:}/results
  [ -d "$src" ] || continue
  # summary tables written at the top of results/
  mkdir -p "$OUT/02_gwas_results/$name"
  find "$src" -maxdepth 1 -type f \( -name "*.tsv" -o -name "*.csv" -o -name "*.json" \) \
    -exec cp {} "$OUT/02_gwas_results/$name/" \;
  for tooldir in "$src"/*/; do
    tool=$(basename "$tooldir")
    [ "$tool" = "prediction" ] && continue
    if [ "$tool" = "figures" ]; then
      mkdir -p "$OUT/02_gwas_results/$name/figures"
      cp -r "$tooldir"/. "$OUT/02_gwas_results/$name/figures/"
      continue
    fi
    for tdir in "$tooldir"/*/; do
      t=$(basename "$tdir")
      d="$OUT/02_gwas_results/$name/$tool/$t"
      find "$tdir" -maxdepth 1 -type f \( -name "*std.tsv" -o -name "*summary.json" -o -name "run*.json" -o -name "run*.log" -o -name "covar*.txt" \) \
        -exec sh -c 'mkdir -p "$1"; cp "$2" "$1/"' _ "$d" {} \;
    done
  done
done

# ---------- 3. Simulation ----------
S="$OUT/03_simulation"
mkdir -p "$S"
for f in sim_results.tsv sim_summary.tsv sim_run.log; do copy "$RED/$f" "$S"; done
for rep in "$RED"/sim/*/; do
  r=$(basename "$rep")
  d="$S/replicates/$r"
  for f in qtl.tsv simulation.json; do copy "$rep/$f" "$d"; done
  # simulated phenotypes only (genotypes are the reduced panel in 01_arabidopsis_inputs)
  find "$rep/SIM" -maxdepth 1 -type f \( -name "*pheno*" -o -name "*.txt" -o -name "*.tsv" \) -size -5M \
    -exec sh -c 'mkdir -p "$1"; cp "$2" "$1/"' _ "$d/phenotype" {} \; 2>/dev/null || true
  find "$rep/results" -type f \( -name "*summary.json" -o -name "run*.json" \) 2>/dev/null | while read -r f; do
    rel=${f#"$rep/results/"}
    mkdir -p "$d/results/$(dirname "$rel")"
    cp "$f" "$d/results/$rel"
  done
done

# ---------- 4. Genomic prediction ----------
P="$OUT/04_prediction"
mkdir -p "$P"
cp "$RED"/results/prediction/* "$P/" 2>/dev/null || true

# ---------- 5. Vitis case study ----------
for pair in "all_95_accessions:$VIT/results" "without_muscadinia_91:$VIT/results_no_muscadine"; do
  name=${pair%%:*}; src=${pair#*:}
  [ -d "$src" ] || continue
  d="$OUT/05_vitis/$name"
  mkdir -p "$d"
  find "$src" -maxdepth 1 -type f \( -name "*.csv" -o -name "*.json" -o -name "*.png" -o -name "*.pdf" \) -exec cp {} "$d/" \;
  [ -d "$src/gemma" ] && find "$src/gemma" -maxdepth 1 -type f \( -name "*.assoc.txt" -o -name "*.log.txt" \) \
    -exec sh -c 'mkdir -p "$1"; cp "$2" "$1/"' _ "$d/gemma" {} \;
done
copy "$VIT/vitis.log" "$OUT/05_vitis/all_95_accessions"
copy "$VIT/vitis_no_muscadine.log" "$OUT/05_vitis/without_muscadinia_91"

# ---------- compress large text tables ----------
find "$OUT" -type f -size +1M \( -name "*.tsv" -o -name "*.csv" -o -name "*.txt" -o -name "*.bim" \) -exec gzip -9 {} +

# ---------- report ----------
echo
echo "Folder: $OUT"
du -sh "$OUT"
du -sh "$OUT"/*
echo
find "$OUT" -type f | sed "s|$OUT/||" | grep -v "^03_simulation/replicates/S[123]_r\(0[2-9]\|1[0-9]\|20\)/" | sort
echo
echo "files in total: $(find "$OUT" -type f | wc -l)"