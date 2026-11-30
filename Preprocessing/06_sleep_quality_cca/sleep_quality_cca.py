"""Fit a five-PC CCA model to one night and stage from Figure 5."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr
from statsmodels.stats.multitest import multipletests
from sklearn.cross_decomposition import CCA
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

def read_features(path):
    table = pd.read_csv(path).set_index("subjects", drop=False, verify_integrity=True)
    return table.loc[table.isna().mean(axis=1) <= 0.5]

def prepare(table):
    features = table.drop(columns=["subjects", "age", "gender"])
    features = features.fillna(features.groupby(table.age).transform("mean"))
    if features.isna().any().any():
        raise ValueError("Some age groups have no observed value for a feature.")
    return features, PCA(n_components=5).fit_transform(StandardScaler().fit_transform(features))

def correlations(u, v):
    a, b = rankdata(u, axis=0), rankdata(v, axis=0)
    a -= a.mean(axis=0)
    b -= b.mean(axis=0)
    return (a*b).sum(axis=0) / np.sqrt((a*a).sum(axis=0)*(b*b).sum(axis=0))

def analyse(objective, subjective, output, raw_phase=False):
    x, y = read_features(objective), read_features(subjective)
    metadata = ["subjects", "age", "gender"]
    usable = y.drop(columns=metadata).eq(0).mean() <= 1/3
    y = y[metadata + list(usable.index[usable])]
    ids = y.index.intersection(x.index, sort=False)
    if raw_phase:
        # Only for input preferred phases measured in radians.
        for col in x.columns:
            key = col.lower()
            if key.startswith("fastphase"):
                x[col] = np.sin(x[col])
            elif key.startswith(("slowphase", "thetaphase")):
                x[col] = np.cos(x[col])
    x, xp = prepare(x.loc[ids])
    y, yp = prepare(y.loc[ids])
    u, v = CCA(n_components=5, scale=False).fit_transform(xp, yp)
    if spearmanr(y["GeneralSleepQuality"], v[:, 0]).statistic < 0:
        u[:, 0] *= -1
        v[:, 0] *= -1
    observed = correlations(u, v)
    rng = np.random.RandomState(42)
    null = np.empty((10000, 5))
    for i in range(len(null)):
        a, b = xp[rng.permutation(len(xp))], yp[rng.permutation(len(yp))]
        null[i] = correlations(*CCA(n_components=5, scale=False, max_iter=1000).fit_transform(a, b))
    output.mkdir(parents=True, exist_ok=True)
    p_values = (1 + (null >= observed).sum(axis=0)) / (1 + len(null))
    q_values = multipletests(p_values, method="fdr_bh")[1]
    pd.DataFrame({"mode": np.arange(1, 6), "rho": observed, "permutation_p": p_values,
                  "fdr_bh_within_five_modes": q_values}).to_csv(output/"modes.csv", index=False)
    pd.DataFrame(np.column_stack([u,v]),index=ids,columns=[f"{k}{i}" for k in ("U","V") for i in range(1,6)]).to_csv(output/"scores.csv")
    rows = [(side, col, spearmanr(table[col], u[:,0]).statistic, spearmanr(table[col], v[:,0]).statistic)
            for side,table in [("objective",x),("subjective",y)] for col in table]
    pd.DataFrame(rows,columns=["side","variable","rho_U1","rho_V1"]).to_csv(output/"loadings.csv",index=False)

if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("night",choices=["first","second"])
    p.add_argument("stage",choices=["N2","N3"])
    p.add_argument("output",type=Path)
    p.add_argument("--input-dir",type=Path,default=Path(__file__).resolve().parents[2]/"Figure_plot"/"Fig.5")
    p.add_argument("--raw-phase-radians", action="store_true", help="Transform raw phase columns before PCA; omit for bundled model inputs.")
    args=p.parse_args()
    prefix=f"Fig5_{args.night}_{args.stage}_"
    analyse(args.input_dir/(prefix+"objective.csv"),args.input_dir/(prefix+"subjective.csv"),args.output,args.raw_phase_radians)
