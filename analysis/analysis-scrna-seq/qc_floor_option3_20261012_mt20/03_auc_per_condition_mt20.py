#!/usr/bin/env python3
""": per-condition AUC at < 20% mt, for Fig 3 B-D and S3's alternates. 2026-12-06.

The 20% counterpart of 's `manuscript 2026/figure work/AUC filter direction/data/auc_floor500_per_condition.csv`
(same columns, same row order rule: one row per gene of the list, sorted by name). Genes: the list the AUC rule gives at
20%, auc_rule_genes_floor500_mt20.csv. Cells: expt3_mt20.h5ad.
AUC as auc_rule.py: lognorm, per gene and condition sorted, trapezoid; per 1,000 cells = AUC / n x 1,000;
log2FC = log2((per1000 + 1) / (per1000_mock + 1)).
Check: the same code on expt3.h5ad's 17,476 floor500 cells with the 10% list reproduces 's 10% table, every
column. Writes auc_floor500_per_condition_mt20.csv.

  ~/Library/jupyterlab-desktop/jlab_server/bin/python3 -I 03_auc_per_condition_mt20.py | tee 03_auc_per_condition_mt20.out.txt
"""
import hashlib, os, numpy as np, pandas as pd, anndata as ad
from scipy.integrate import trapezoid

HERE = os.path.dirname(os.path.abspath(__file__))
MS = "./"
TEN = os.path.join(HERE, "../qc_floor_option3_20261012/")
C10 = MS + "figure work/AUC filter direction/data/auc_floor500_per_condition.csv"
ORDER = ["mock", "30/0", "60/0", "60/30 guhcl", "60/30 medium", "60/60 medium"]
NM = ORDER[1:]
MD5 = {MS + "expt3.h5ad": "605787bc44a23b830239043d9f8b4598", C10: "3a31e6ddc89fa9aa22419b6f8a7bfb98",
       TEN + "expt3_cells_floor500.csv": "2681807742a898b1408ce301639745d6",
       TEN + "auc_rule_genes_floor500.csv": "0565f040c4046edc718d8d694a986a16"}


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


for p, h in MD5.items():
    assert md5(p) == h, "input changed on disk: " + p


def per_condition(path, mask, genelist):
    a = ad.read_h5ad(path)
    G = genelist.sort_values("gene").reset_index(drop=True)
    idx = [a.var_names.get_loc(g) for g in G.gene]
    X = a.layers["lognorm"][:, idx]
    X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
    cond = a.obs["condition"].astype(str).values
    if mask is None:
        mask = np.ones(a.n_obs, bool)
    out = pd.DataFrame({"gene": G.gene, "direction": G.direction}).set_index("gene")
    N = {}
    for c in ORDER:
        m = np.sort(X[mask & (cond == c)], axis=0)
        N[c] = m.shape[0]
        A = trapezoid(m, np.arange(m.shape[0]), axis=0)
        out["AUC_" + c] = A
        out["AUCper1000_" + c] = A / N[c] * 1000
    for c in NM:
        out["log2FC_per1000_" + c] = np.log2((out["AUCper1000_" + c] + 1) / (out["AUCper1000_mock"] + 1))
    for c in ORDER:
        out["n_cells_" + c] = N[c]
    return out, N


# check: 10% cells and list against 's table
F = pd.read_csv(TEN + "expt3_cells_floor500.csv")
o10, n10 = per_condition(MS + "expt3.h5ad", F.keep_floor500.values, pd.read_csv(TEN + "auc_rule_genes_floor500.csv"))
ref = pd.read_csv(C10, index_col=0)
assert list(ref.columns) == list(o10.columns) and list(ref.index) == list(o10.index)
assert (ref.direction == o10.direction).all()
num = [c for c in ref.columns if c != "direction"]
rel = (np.abs(o10[num].values - ref[num].values) / np.maximum(np.abs(ref[num].values), 1)).max()
assert rel < 1e-5, rel
print("check: this code at 10%% reproduces Chat C's auc_floor500_per_condition.csv: %d genes, %d columns, max relative "
      "diff %.1e" % (len(ref), len(ref.columns), rel))

# 20%
L20 = pd.read_csv(os.path.join(HERE, "auc_rule_genes_floor500_mt20.csv"))
o20, n20 = per_condition(os.path.join(HERE, "expt3_mt20.h5ad"), None, L20)
chk = L20.set_index("gene").loc[o20.index]
d = max(np.abs(o20["log2FC_per1000_" + c].values - chk["log2FC_per1000_" + c].values).max() for c in NM)
assert d < 1e-4, d
print("20%%: %d genes; cells %s; log2FC equal auc_rule_genes_floor500_mt20.csv (max |diff| %.1e)"
      % (len(o20), ", ".join("%s %d" % (c, n20[c]) for c in ORDER), d))
o20.to_csv(os.path.join(HERE, "auc_floor500_per_condition_mt20.csv"))
print("wrote auc_floor500_per_condition_mt20.csv")
