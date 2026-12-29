#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) Ye-Lab (PKU-IAAS)
"""Benchmark step 01: build the common input for every GWAS tool.

Reads the 1001 Genomes imputed SNP matrix (HDF5, 0/1 calls for inbred
accessions) and the AraPheno flowering-time tables, and writes one PLINK
dataset per trait with identical filtering:

  1. keep accessions that have both a genotype and the trait value;
  2. keep SNPs with minor allele frequency >= --maf in the samples of
     *every* trait, so all traits share one SNP set;
  3. thin the SNPs evenly along the genome to about --target-snps,
     keeping every SNP inside the --keep-region windows (positive-control
     genes such as FLC and FRI).

The HDF5 file is read in blocks, so memory stays below about 1 GB.

Output (per trait):  <out>/<trait>/geno.bed/.bim/.fam  and  pheno.txt
Output (shared):     <out>/prepare_summary.json  (counts after each step)
"""
import argparse
import csv
import json
import time
from pathlib import Path

import h5py
import numpy as np

# REF/ALT letters are not stored in the HDF5 matrix (0 = reference,
# 1 = alternative). Fixed placeholder letters are written instead; they
# only label the two alleles and do not affect any test.
REF_CODE, ALT_CODE = "A", "G"


def read_phenotype(path):
    """Return trait name and {accession_id: value}; duplicates are averaged."""
    values, trait = {}, None
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            trait = row["phenotype_name"]
            v = row["phenotype_value"].strip()
            if not v or v.upper() == "NA":
                continue
            values.setdefault(row["accession_id"].strip(), []).append(float(v))
    dup = sum(1 for v in values.values() if len(v) > 1)
    return trait, {k: float(np.mean(v)) for k, v in values.items()}, dup


def parse_region(text):
    chrom, span = text.split(":")
    start, end = span.replace(",", "").split("-")
    return int(chrom.lower().replace("chr", "")), int(start), int(end)


def chromosome_of_rows(chr_regions, n_rows):
    chrom = np.zeros(n_rows, dtype=np.int8)
    for i, (a, b) in enumerate(chr_regions):
        chrom[a:b] = i + 1
    return chrom


def pack_bed_rows(g):
    """PLINK .bed bytes for 0/1 homozygous calls, SNP-major.

    In the .bim the first allele (A1) is ALT, so ALT/ALT -> 00 and
    REF/REF -> 11 (PLINK 1 encoding, low bits first).
    """
    m, n = g.shape
    codes = np.where(g == 1, 0, 3).astype(np.uint8)
    pad = (-n) % 4
    if pad:
        codes = np.concatenate([codes, np.zeros((m, pad), np.uint8)], axis=1)
    codes = codes.reshape(m, -1, 4)
    return (codes[:, :, 0] | (codes[:, :, 1] << 2) | (codes[:, :, 2] << 4)
            | (codes[:, :, 3] << 6)).astype(np.uint8)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5", required=True, help="imputed_snps_binary.hdf5")
    ap.add_argument("--pheno", required=True, nargs="+", help="AraPheno CSV files (one trait each)")
    ap.add_argument("--out", required=True, help="output folder")
    ap.add_argument("--maf", type=float, default=0.05)
    ap.add_argument("--target-snps", type=int, default=400_000)
    ap.add_argument("--keep-region", action="append", default=[],
                    help="CHR:START-END kept in full, e.g. Chr5:3123382-3229448 (repeatable)")
    ap.add_argument("--block", type=int, default=50_000, help="SNP rows read per block")
    args = ap.parse_args(argv)

    t0 = time.time()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    regions = [parse_region(r) for r in args.keep_region]

    traits = [read_phenotype(p) for p in args.pheno]
    with h5py.File(args.h5, "r") as f:
        accessions = f["accessions"][:].astype(str)
        positions = f["positions"][:]
        chr_regions = f["positions"].attrs["chr_regions"]
        snps = f["snps"]
        n_rows, n_acc = snps.shape
        assert n_acc == len(accessions), "snps must be SNPs x accessions"
        chrom = chromosome_of_rows(chr_regions, n_rows)
        acc_index = {a: i for i, a in enumerate(accessions)}

        summary = {"input": {"accessions": int(n_acc), "snps": int(n_rows)},
                   "maf": args.maf, "target_snps": args.target_snps,
                   "keep_regions": args.keep_region, "traits": {}}
        cols = []
        for trait, values, dup in traits:
            ids = [a for a in accessions if a in values]
            cols.append(np.array([acc_index[a] for a in ids]))
            summary["traits"][trait] = {"phenotyped": len(values), "duplicates_averaged": dup,
                                        "genotyped_and_phenotyped": len(ids)}
            print(f"{trait}: {len(values)} phenotyped, {len(ids)} with genotypes")

        # pass 1: allele frequency in each trait's samples
        keep_maf = np.ones(n_rows, dtype=bool)
        for start in range(0, n_rows, args.block):
            block = snps[start:start + args.block]
            for c in cols:
                p = block[:, c].mean(axis=1)
                keep_maf[start:start + len(block)] &= np.minimum(p, 1 - p) >= args.maf
            if start // args.block % 20 == 0:
                print(f"  pass 1: {start + len(block):,}/{n_rows:,} SNPs", flush=True)
        n_maf = int(keep_maf.sum())

        # thinning: even stride over MAF-passing SNPs + every SNP in kept regions
        idx = np.flatnonzero(keep_maf)
        stride = max(1, int(np.ceil(len(idx) / args.target_snps)))
        selected = np.zeros(n_rows, dtype=bool)
        selected[idx[::stride]] = True
        in_region = np.zeros(n_rows, dtype=bool)
        for c, a, b in regions:
            in_region |= (chrom == c) & (positions >= a) & (positions <= b)
        selected |= keep_maf & in_region
        sel = np.flatnonzero(selected)
        summary["snps_after_maf"] = n_maf
        summary["thinning_stride"] = stride
        summary["snps_in_keep_regions"] = int((keep_maf & in_region).sum())
        summary["snps_final"] = int(len(sel))
        print(f"MAF >= {args.maf}: {n_maf:,} SNPs; stride {stride}; final {len(sel):,} SNPs")

        # pass 2: write one PLINK dataset per trait
        handles = []
        for (trait, values, _), c in zip(traits, cols):
            d = out / trait
            d.mkdir(exist_ok=True)
            ids = accessions[c]
            with open(d / "geno.fam", "w") as fam, open(d / "pheno.txt", "w") as ph:
                ph.write(f"FID\tIID\t{trait}\n")
                for a in ids:
                    fam.write(f"{a} {a} 0 0 0 {values[a]:g}\n")
                    ph.write(f"{a}\t{a}\t{values[a]:g}\n")
            bed = open(d / "geno.bed", "wb")
            bed.write(bytes([0x6C, 0x1B, 0x01]))
            handles.append((bed, open(d / "geno.bim", "w"), c))

        for start in range(0, n_rows, args.block):
            stop = min(start + args.block, n_rows)
            local = sel[(sel >= start) & (sel < stop)]
            if not len(local):
                continue
            block = snps[start:stop][local - start]
            bim_lines = "".join(f"{chrom[i]}\t{chrom[i]}:{positions[i]}\t0\t{positions[i]}\t{ALT_CODE}\t{REF_CODE}\n"
                                for i in local)
            for bed, bim, c in handles:
                bed.write(pack_bed_rows(block[:, c]).tobytes())
                bim.write(bim_lines)
        for bed, bim, _ in handles:
            bed.close()
            bim.close()

    summary["per_chromosome"] = {f"Chr{k}": int((chrom[sel] == k).sum()) for k in range(1, 6)}
    summary["allele_codes"] = f"A1 (ALT) = {ALT_CODE}, A2 (REF) = {REF_CODE}; placeholders, not real bases"
    summary["seconds"] = round(time.time() - t0, 1)
    (out / "prepare_summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()