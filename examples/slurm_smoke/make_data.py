"""Small simulated dataset for testing PlantOmicsGWAS on a cluster.

Writes data/geno.{bed,bim,fam} (120 samples x 600 SNPs on 3 chromosomes)
and data/pheno.txt with one causal SNP (chr1, 38000 bp; SNP id chr1:38000).

    python make_data.py
"""

from pathlib import Path

import numpy as np
from pysnptools.snpreader import Bed, SnpData

rng = np.random.default_rng(7)
n, m, causal = 120, 600, 37
out = Path(__file__).resolve().parent / "data"
out.mkdir(exist_ok=True)

G = rng.binomial(2, rng.uniform(0.1, 0.5, m), (n, m)).astype(float)
chrom = np.repeat([1, 2, 3], m // 3)
pos = np.tile(np.arange(1, m // 3 + 1) * 1000, 3)
sid = np.array([f"chr{c}:{p}" for c, p in zip(chrom, pos)])
iid = np.array([[f"S{i:03d}", f"S{i:03d}"] for i in range(n)])
Bed.write(str(out / "geno"),
          SnpData(iid=iid, sid=sid, val=G,
                  pos=np.column_stack([chrom, np.zeros(m), pos]).astype(float)),
          count_A1=False, _require_float32_64=False)

y = 1.5 * (G[:, causal] - G[:, causal].mean()) + rng.normal(size=n)
with open(out / "pheno.txt", "w") as handle:
    for (fid, ind), value in zip(iid, y):
        handle.write(f"{fid} {ind} {value:.6f}\n")

print(f"Wrote {out}/geno.bed (n={n}, m={m}); causal SNP {sid[causal]}")