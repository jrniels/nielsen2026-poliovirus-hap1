#!/usr/bin/env python3
""": the AUC gene rule (author 10-12) on expt 3's cells at < 20% mt. 2026-12-06.

Rule, unchanged: over every protein-coding gene, raw AUC >= 100 in any of the six conditions (mock included), and a
twofold change on AUC per 1,000 cells against mock in any infected condition; up = log2FC >= 1 somewhere, down <= -1,
both = up and down in different conditions. AUC as supp 01 computes it (each gene's lognorm sorted per condition,
trapezoid). rule below is../r254_r262_auc_rule_20261012/auc_rule.py's, copied verbatim.
Check: the same code on expt3.h5ad's 17,476 floor500 cells reproduces auc_rule_genes_floor500.csv (genes, directions
and every value). Then on expt3_mt20.h5ad (17,718 cells). Writes auc_rule_genes_floor500_mt20.csv (same columns) and
gene_list_change_mt20.csv.

  ~/Library/jupyterlab-desktop/jlab_server/bin/python3 -I 02_auc_rule_mt20.py | tee 02_auc_rule_mt20.out.txt
"""
import hashlib, os, numpy as np, pandas as pd, anndata as ad
from scipy.integrate import trapezoid

HERE = os.path.dirname(os.path.abspath(__file__))
MS = "./"
TEN = os.path.join(HERE, "../qc_floor_option3_20261012/")
PCREF = "~/Desktop/cameron lab/fos 2025/paper figures/drafts/every cell x every protein coding gene.csv"
ORDER = ["mock", "30/0", "60/0", "60/30 guhcl", "60/30 medium", "60/60 medium"]
NM = ORDER[1:]
MD5 = {MS + "expt3.h5ad": "605787bc44a23b830239043d9f8b4598",
       TEN + "expt3_cells_floor500.csv": "2681807742a898b1408ce301639745d6",
       TEN + "auc_rule_genes_floor500.csv": "0565f040c4046edc718d8d694a986a16",
       os.path.join(HERE, "../r254_r262_auc_rule_20261012/auc_rule.py"): "f6ec41a2500d3434bafb2ba27c001ed2"}


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


for p, h in MD5.items():
    assert md5(p) == h, "input changed on disk: " + p
pc = set(pd.read_csv(PCREF, nrows=0, low_memory=False).columns.str.strip())


def load(path):
    a = ad.read_h5ad(path)
    keepg = np.isin(a.var_names.to_numpy(), list(pc))
    X = a.layers["lognorm"][:, keepg]
    X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
    return a, a.var_names.to_numpy()[keepg], X, a.obs["condition"].astype(str).values


def rule(X, genes, cond, cellmask):  # verbatim from auc_rule.py, with X, genes, cond passed in
    A, N = {}, {}
    for c in ORDER:
        m = np.sort(X[cellmask & (cond == c)], axis=0)
        A[c], N[c] = trapezoid(m, np.arange(m.shape[0]), axis=0), m.shape[0]
    A = pd.DataFrame(A, index=genes)[ORDER]
    PK = pd.DataFrame({c: A[c] / N[c] * 1000 for c in ORDER})
    LN = pd.DataFrame({c: np.log2((PK[c] + 1) / (PK["mock"] + 1)) for c in NM})
    floor = (A >= 100).any(axis=1)
    up = set(A.index[floor & (LN >= 1).any(axis=1)])
    dn = set(A.index[floor & (LN <= -1).any(axis=1)])
    return {"up": up, "down": dn, "both": up & dn, "up_only": up - dn, "down_only": dn - up, "N": N, "A": A, "LN": LN}


def table(R):  # as 06_adopted_gene_rule.py writes it
    rows = []
    for g in sorted(R["up"] | R["down"]):
        rows.append({"gene": g, "direction": "both" if g in R["both"] else "up" if g in R["up"] else "down",
                     **{"log2FC_per1000_" + c: R["LN"].loc[g, c] for c in NM}, "raw_AUC_max": R["A"].loc[g].max()})
    return pd.DataFrame(rows)


# check: the 10% list
a, genes, X, cond = load(MS + "expt3.h5ad")
F = pd.read_csv(TEN + "expt3_cells_floor500.csv")
assert (F.obs_name.values == a.obs_names.values).all()
R10 = rule(X, genes, cond, F.keep_floor500.values)
T10 = table(R10)
ref = pd.read_csv(TEN + "auc_rule_genes_floor500.csv")
assert list(T10.gene) == list(ref.gene) and list(T10.direction) == list(ref.direction)
num = [c for c in ref.columns if c not in ("gene", "direction")]
dmax = np.abs(T10[num].values.astype(float) - ref[num].values.astype(float)).max()
assert dmax < 1e-4, dmax
print("check: this code on the %d floor500 cells at < 10%% reproduces auc_rule_genes_floor500.csv: %d genes, "
      "directions equal, values max |diff| %.1e" % (F.keep_floor500.sum(), len(ref), dmax))
print("  < 10%%: induced %d (up only %d + both %d), reduced %d; cells %s" % (len(R10["up"]), len(R10["up_only"]),
      len(R10["both"]), len(R10["down"]), ", ".join("%s %d" % (c, R10["N"][c]) for c in ORDER)))
del a, X

# the 20% list
b, genes20, X20, cond20 = load(os.path.join(HERE, "expt3_mt20.h5ad"))
assert b.n_obs == 17718 and (genes20 == genes).all()
R20 = rule(X20, genes20, cond20, np.ones(b.n_obs, bool))
T20 = table(R20)
print("  < 20%%: induced %d (up only %d + both %d), reduced %d; cells %s" % (len(R20["up"]), len(R20["up_only"]),
      len(R20["both"]), len(R20["down"]), ", ".join("%s %d" % (c, R20["N"][c]) for c in ORDER)))
print("  both directions at 20%%: %s" % (", ".join(sorted(R20["both"])) or "none"))
T20.to_csv(os.path.join(HERE, "auc_rule_genes_floor500_mt20.csv"), index=False)

# what changed
rows = []
for k, lab in (("up", "induced"), ("down", "reduced"), ("both", "both")):
    for g in sorted(R20[k] - R10[k]):
        rows.append({"set": lab, "change": "added at 20%", "gene": g})
    for g in sorted(R10[k] - R20[k]):
        rows.append({"set": lab, "change": "dropped at 20%", "gene": g})
D = pd.DataFrame(rows, columns=["set", "change", "gene"])
for i, r in D.iterrows():
    g = r.gene
    A10, A20 = R10["A"].loc[g].max(), R20["A"].loc[g].max()
    D.loc[i, "raw_AUC_max_10"], D.loc[i, "raw_AUC_max_20"] = A10, A20
    D.loc[i, "log2FC_max_10"], D.loc[i, "log2FC_max_20"] = R10["LN"].loc[g].max(), R20["LN"].loc[g].max()
    D.loc[i, "log2FC_min_10"], D.loc[i, "log2FC_min_20"] = R10["LN"].loc[g].min(), R20["LN"].loc[g].min()
D.to_csv(os.path.join(HERE, "gene_list_change_mt20.csv"), index=False)
print("\nchanges vs the floor500 list (10%%): %s" % ("none" if D.empty else ""))
if not D.empty:
    print(D.round(3).to_string(index=False))
# how close the unchanged genes are: largest per-gene shift in the plotted log2FC
both = sorted((R10["up"] | R10["down"]) & (R20["up"] | R20["down"]))
sh = (R20["LN"].loc[both] - R10["LN"].loc[both]).abs()
print("\ngenes in both lists: %d; log2FC per 1,000 cells vs mock shifts by at most %.3f (median of per-gene max %.3f)"
      % (len(both), sh.values.max(), sh.max(axis=1).median()))
print("wrote auc_rule_genes_floor500_mt20.csv (%d genes), gene_list_change_mt20.csv (%d rows)" % (len(T20), len(D)))
