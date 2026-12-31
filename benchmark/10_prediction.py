#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) Ye-Lab (PKU-IAAS)
"""Benchmark step 10: genomic prediction accuracy by repeated k-fold cross-validation.

Models are those of PlantOmicsGWAS with the settings its `predict` command uses:
  GBLUP (REML)    plantvarfilter.gblup.GBLUPRegressor (penalty from REML variance components)
  Ridge           sklearn Ridge, alpha 1.0
  Random Forest   200 trees
  XGBoost         200 rounds, learning rate 0.1, maximum depth 3
Every model sees exactly the same folds (KFold, shuffled with the repeat number
as seed). Accuracy is Pearson's r between predicted and observed values in the
held-out fold; the mean over the k folds of one repeat is one replicate.

Markers: the LD-pruned SNPs of step 02 (prune.prune.in), the usual input for
genomic prediction; --markers all uses every SNP of the panel.

Output: <bench>/results/prediction/<trait>_folds.tsv (one row per model, repeat, fold)
        <bench>/results/prediction/prediction_summary.tsv
Usage:  python benchmark/10_prediction.py --bench ~/data/arabidopsis/bench100k --repeats 5
"""
import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import Ridge
from sklearn.model_selection import KFold


def read_genotypes(trait_dir, markers):
    from pysnptools.snpreader import Bed

    bed = Bed(str(trait_dir / "geno"), count_A1=True)
    if markers == "pruned":
        keep = set(pd.read_csv(trait_dir / "prune.prune.in", header=None)[0].astype(str))
        idx = [i for i, s in enumerate(bed.sid) if s in keep]
        bed = bed[:, idx]
    X = bed.read(dtype="float32").val
    col_mean = np.nanmean(X, axis=0)
    X = np.where(np.isnan(X), col_mean, X)  # imputed panel: normally no missing values
    iid = bed.iid[:, 1].astype(str)
    return X, iid


def models(threads):
    import xgboost as xgb
    from plantvarfilter.gblup import GBLUPRegressor

    return {
        "GBLUP (REML)": lambda seed: GBLUPRegressor(),
        "Ridge (alpha 1)": lambda seed: Ridge(alpha=1.0),
        "Random Forest": lambda seed: RandomForestRegressor(n_estimators=200, n_jobs=threads, random_state=seed),
        "XGBoost": lambda seed: xgb.XGBRegressor(objective="reg:squarederror", n_estimators=200,
                                                 learning_rate=0.1, max_depth=3, n_jobs=threads,
                                                 random_state=seed, tree_method="hist"),
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bench", required=True)
    ap.add_argument("--traits", default="FT10,FT16")
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--repeats", type=int, default=5)
    ap.add_argument("--markers", choices=["pruned", "all"], default="pruned")
    ap.add_argument("--models", default=None, help="comma-separated subset of model names")
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args()
    bench = Path(a.bench).expanduser().resolve()
    out = bench / "results" / "prediction"
    out.mkdir(parents=True, exist_ok=True)
    zoo = models(a.threads)
    if a.models:
        zoo = {k: v for k, v in zoo.items() if k in a.models.split(",")}

    summary = []
    for trait in a.traits.split(","):
        d = bench / trait
        X, iid = read_genotypes(d, a.markers)
        ph = pd.read_csv(d / "pheno.txt", sep="\t", dtype={"IID": str}).set_index("IID")[trait]
        y = ph.reindex(iid).to_numpy(dtype=float)
        ok = ~np.isnan(y)
        X, y = X[ok], y[ok]
        print(f"{trait}: {X.shape[0]} accessions x {X.shape[1]} markers ({a.markers})", flush=True)
        rows = []
        for name, make in zoo.items():
            t0 = time.time()
            for rep in range(1, a.repeats + 1):
                kf = KFold(n_splits=a.folds, shuffle=True, random_state=rep)
                for fold, (tr, te) in enumerate(kf.split(X), 1):
                    m = make(rep).fit(X[tr], y[tr])
                    pred = m.predict(X[te])
                    r = float(np.corrcoef(pred, y[te])[0, 1])
                    rows.append({"trait": trait, "model": name, "repeat": rep, "fold": fold, "r": r,
                                 "h2": float(getattr(m, "h2_", np.nan))})
            secs = time.time() - t0
            df = pd.DataFrame([x for x in rows if x["model"] == name])
            per_rep = df.groupby("repeat").r.mean()
            summary.append({"trait": trait, "model": name, "markers": X.shape[1], "folds": a.folds,
                            "repeats": a.repeats, "r_mean": round(per_rep.mean(), 3),
                            "r_sd": round(per_rep.std(ddof=1), 3) if a.repeats > 1 else np.nan,
                            "h2_reml": round(df.h2.mean(), 3) if df.h2.notna().any() else np.nan,
                            "seconds_per_fold": round(secs / (a.folds * a.repeats), 1)})
            print(f"  {name}: r = {per_rep.mean():.3f} (sd {summary[-1]['r_sd']}), "
                  f"{summary[-1]['seconds_per_fold']} s per fold", flush=True)
        pd.DataFrame(rows).to_csv(out / f"{trait}_folds.tsv", sep="\t", index=False)
    s = pd.DataFrame(summary)
    s.to_csv(out / "prediction_summary.tsv", sep="\t", index=False)
    print(s.to_string(index=False))


if __name__ == "__main__":
    main()