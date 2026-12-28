"""Small simulated population for end-to-end tests of PlantOmicsGWAS.

Writes, under the output folder (default: ./data next to this script):

  reference/genome.fa        2 chromosomes (60 kb each by default)
  fastq/<sample>_R1.fastq.gz  paired-end 2 x 100 bp reads, about 8x per sample
  fastq/<sample>_R2.fastq.gz
  samples.tsv                sample, reads1, reads2
  pheno.txt                  FID IID value (one causal SNP)
  truth.tsv                  every simulated SNP with its ALT-allele count per sample
  genes.gtf                  one gene around the causal SNP plus decoys

    python make_data.py [--out DIR] [--samples 60] [--chrom-length 60000]
                        [--coverage 8] [--seed 11]

The causal SNP sits in the middle of chr1 (chr1:30000 with the defaults).
"""

from __future__ import annotations

import argparse
import gzip
from pathlib import Path

import numpy as np

READ_LEN = 100
INSERT_MEAN, INSERT_SD = 300, 30
ERROR_RATE = 0.002
SNP_SPACING = 250          # one SNP every ~250 bp
BASES = np.array(list("ACGT"))
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def simulate(
    out: Path,
    n_samples: int = 60,
    seed: int = 11,
    chrom_length: int = 60_000,
    coverage: float = 8,
) -> dict:
    if chrom_length < 5_000:
        raise ValueError("chrom_length must be at least 5000 bp")
    rng = np.random.default_rng(seed)
    CHROMS = {"chr1": chrom_length, "chr2": chrom_length}
    CAUSAL = ("chr1", chrom_length // 2)  # position of the causal SNP (1-based)
    out.mkdir(parents=True, exist_ok=True)
    (out / "reference").mkdir(exist_ok=True)
    (out / "fastq").mkdir(exist_ok=True)

    ref = {c: BASES[rng.integers(0, 4, n)] for c, n in CHROMS.items()}
    with open(out / "reference" / "genome.fa", "w") as fh:
        for c, seq in ref.items():
            fh.write(f">{c}\n")
            s = "".join(seq)
            for i in range(0, len(s), 60):
                fh.write(s[i:i + 60] + "\n")

    # SNP sites, avoiding the first and last read length of each chromosome
    snps = []
    for c, n in CHROMS.items():
        grid = np.arange(500, n - 500, SNP_SPACING)
        for p in grid + rng.integers(-60, 61, len(grid)):
            snps.append((c, int(p)))
    if CAUSAL not in snps:
        snps = [s for s in snps if not (s[0] == CAUSAL[0] and abs(s[1] - CAUSAL[1]) < 120)]
        snps.append(CAUSAL)
    snps.sort(key=lambda s: (s[0], s[1]))
    m = len(snps)

    alt = []
    for c, p in snps:
        r = ref[c][p - 1]
        choices = [b for b in "ACGT" if b != r]
        alt.append(choices[rng.integers(0, 3)])
    freq = rng.uniform(0.2, 0.5, m)
    causal_idx = snps.index(CAUSAL)
    freq[causal_idx] = 0.4

    samples = [f"S{i + 1:02d}" for i in range(n_samples)]
    haps = rng.random((n_samples, 2, m)) < freq   # True = ALT allele
    geno = haps.sum(axis=1)

    rows = []
    for si, name in enumerate(samples):
        genome = []
        for h in range(2):
            seqs = {c: ref[c].copy() for c in CHROMS}
            for j, (c, p) in enumerate(snps):
                if haps[si, h, j]:
                    seqs[c][p - 1] = alt[j]
            genome.append({c: "".join(s) for c, s in seqs.items()})
        r1 = out / "fastq" / f"{name}_R1.fastq.gz"
        r2 = out / "fastq" / f"{name}_R2.fastq.gz"
        _write_reads(rng, genome, name, r1, r2, CHROMS, coverage)
        rows.append((name, r1.name, r2.name))

    with open(out / "samples.tsv", "w") as fh:
        fh.write("sample\treads1\treads2\n")
        for name, a, b in rows:
            fh.write(f"{name}\tfastq/{a}\tfastq/{b}\n")

    g = geno[:, causal_idx].astype(float)
    y = 2.0 * (g - g.mean()) / g.std() + rng.normal(size=n_samples)
    with open(out / "pheno.txt", "w") as fh:
        for name, value in zip(samples, y):
            fh.write(f"{name} {name} {value:.6f}\n")

    with open(out / "truth.tsv", "w") as fh:
        fh.write("chrom\tpos\tref\talt\tfreq\tcausal\t" + "\t".join(samples) + "\n")
        for j, (c, p) in enumerate(snps):
            fh.write(
                f"{c}\t{p}\t{ref[c][p - 1]}\t{alt[j]}\t{freq[j]:.3f}\t{int(j == causal_idx)}\t"
                + "\t".join(str(int(v)) for v in geno[:, j]) + "\n"
            )

    with open(out / "genes.gtf", "w") as fh:
        mid = CAUSAL[1]
        genes = [("chr1", mid - 500, mid + 800, "GENE_CAUSAL"),
                 ("chr1", chrom_length // 6, chrom_length // 6 + 1_000, "GENE_A"),
                 ("chr2", 2 * chrom_length // 3, 2 * chrom_length // 3 + 1_500, "GENE_B")]
        for c, s, e, gid in genes:
            fh.write(f'{c}\tsim\tgene\t{s}\t{e}\t.\t+\t.\tgene_id "{gid}"; gene_name "{gid}";\n')

    return {"samples": samples, "snps": snps, "causal": f"{CAUSAL[0]}:{CAUSAL[1]}"}


def _mutate(seq: str, rng) -> str:
    arr = np.array(list(seq))
    hits = rng.random(len(arr)) < ERROR_RATE
    if hits.any():
        arr[hits] = BASES[rng.integers(0, 4, hits.sum())]
    return "".join(arr)


def _write_reads(rng, genome, name, r1_path, r2_path, CHROMS, coverage):
    total = sum(CHROMS.values())
    n_pairs = int(coverage * total / (2 * READ_LEN))
    chroms = list(CHROMS)
    weights = np.array([CHROMS[c] for c in chroms], float) / total
    qual = "I" * READ_LEN
    with gzip.open(r1_path, "wt", compresslevel=1) as f1, gzip.open(r2_path, "wt", compresslevel=1) as f2:
        for k in range(n_pairs):
            c = chroms[rng.choice(len(chroms), p=weights)]
            hap = genome[rng.integers(0, 2)][c]
            ins = max(READ_LEN + 20, int(rng.normal(INSERT_MEAN, INSERT_SD)))
            start = rng.integers(0, len(hap) - ins)
            frag = hap[start:start + ins]
            if rng.random() < 0.5:
                frag = frag.translate(COMPLEMENT)[::-1]
            a = _mutate(frag[:READ_LEN], rng)
            b = _mutate(frag[-READ_LEN:].translate(COMPLEMENT)[::-1], rng)
            f1.write(f"@{name}_{k}/1\n{a}\n+\n{qual}\n")
            f2.write(f"@{name}_{k}/2\n{b}\n+\n{qual}\n")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", default=str(Path(__file__).resolve().parent / "data"))
    parser.add_argument("--samples", type=int, default=60)
    parser.add_argument("--chrom-length", type=int, default=60_000)
    parser.add_argument("--coverage", type=float, default=8)
    parser.add_argument("--seed", type=int, default=11)
    args = parser.parse_args(argv)
    info = simulate(Path(args.out), args.samples, args.seed, args.chrom_length, args.coverage)
    print(f"Wrote {len(info['samples'])} samples, {len(info['snps'])} SNPs to {args.out}; "
          f"causal SNP {info['causal']}")


if __name__ == "__main__":
    main()