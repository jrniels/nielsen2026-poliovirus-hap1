#!/usr/bin/env python3
""" (2) and: the AUC gene rule, run fresh over every protein-coding gene, in both directions,
with all cells and with the 172 Scrublet-flagged cells excluded.

Rule: raw AUC >= 100 in any of the six conditions (mock included), and a twofold change on AUC per
1,000 cells against mock in any infected condition. Up = log2FC >= 1 somewhere; down = log2FC <= -1 somewhere;
both = up and down in different conditions. AUC exactly as supp 01 computes it (cells sorted per gene, trapezoid).
scRNA-seq expt 3 only. Read only.

  python3 auc_rule.py | tee auc_rule.out.txt
"""
import anndata as ad, numpy as np, pandas as pd
from scipy.integrate import trapezoid

MS = "./"
S1 = MS + "figure work/AUC filter direction/data/"
PCREF = "~/Desktop/cameron lab/fos 2025/paper figures/drafts/every cell x every protein coding gene.csv"
ORDER = ["mock", "30/0", "60/0", "60/30 guhcl", "60/30 medium", "60/60 medium"]
NM = ORDER[1:]

a = ad.read_h5ad(MS + "expt3.h5ad")
assert a.n_obs == 17517
pc = set(pd.read_csv(PCREF, nrows=0, low_memory=False).columns.str.strip())
keepg = np.isin(a.var_names.to_numpy(), list(pc))
genes = a.var_names.to_numpy()[keepg]
X = a.layers["lognorm"][:, keepg]
X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
cond = a.obs["condition"].astype(str).values
dbl = a.obs["predicted_doublet"].astype(bool).values
assert dbl.sum() == 172
# lognorm is per-cell (normalize_total + log1p): dropping cells leaves the others' values unchanged
_x = a.layers["lognorm"][:500]
_x = _x.toarray() if hasattr(_x, "toarray") else np.asarray(_x)
tot = np.expm1(_x.astype(np.float64)).sum(axis=1)
assert np.allclose(tot, 1e4, rtol=1e-4)
print("protein-coding genes in expt3.h5ad: %d | Scrublet-flagged cells: %d" % (len(genes), dbl.sum()))
print("lognorm is per-cell normalize_total(1e4) + log1p (first 500 cells, all genes: sum of expm1 %.1f to %.1f),"
      " so dropping cells leaves every other cell's values unchanged" % (tot.min(), tot.max()))

def rule(cellmask):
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

ALL = rule(np.ones(a.n_obs, bool))
NOD = rule(~dbl)
for lab, R in (("all cells", ALL), ("without the 172", NOD)):
    print("\n%s — cells per condition: %s" % (lab, ", ".join("%s %d" % (c, R["N"][c]) for c in ORDER)))
    print("  induced (up anywhere) %d = up only %d + both %d | reduced (down anywhere) %d = down only %d + both %d"
          % (len(R["up"]), len(R["up_only"]), len(R["both"]), len(R["down"]), len(R["down_only"]), len(R["both"])))
    print("  both directions: %s" % (", ".join(sorted(R["both"])) or "none"))

# against what is on record
G = pd.read_csv(S1 + "supp_auc_direction_genes.csv").set_index(pd.read_csv(S1 + "supp_auc_direction_genes.csv").columns[0])
F = pd.read_csv(S1 + "auc_floor_per_cell.csv").set_index("gene")
the142 = set(F.index[F["in the 142"].astype(bool)]); the143 = the142 | {"ADAM32"}
assert len(the142) == 142
old_red = set(G.index[(G["set"] == "reduced") & G["passes_after_per_1000_cells"].astype(bool)])
old_both = set(G.index[(G["set"] == "both directions") & G["passes_after_per_1000_cells"].astype(bool)])
print("\non record: the 143 (142 + ADAM32); old reduced side (of the 267, kept per 1,000 cells) %d; old 'both' kept %d (%s)"
      % (len(old_red), len(old_both), ", ".join(sorted(old_both))))
print("\nR254 (2), all cells, fresh over all protein-coding genes:")
print("  induced == the 143: %s%s" % (ALL["up"] == the143,
      "" if ALL["up"] == the143 else " | joins %s | leaves %s" % (sorted(ALL["up"] - the143), sorted(the143 - ALL["up"]))))
print("  reduced (down anywhere): %d; of the old 30: %d kept; new %d: %s" % (len(ALL["down"]), len(ALL["down"] & old_red),
      len(ALL["down"] - old_red - old_both), ", ".join(sorted(ALL["down"] - old_red - old_both))))
print("  old 30 not reduced now: %s" % (", ".join(sorted(old_red - ALL["down"])) or "none"))

print("\nR262, without the 172 Scrublet-flagged cells, against all cells:")
for k in ("up", "down", "both"):
    j, l = sorted(NOD[k] - ALL[k]), sorted(ALL[k] - NOD[k])
    print("  %-5s %d -> %d | joins: %s | leaves: %s" % (k, len(ALL[k]), len(NOD[k]), ", ".join(j) or "none", ", ".join(l) or "none"))
for g in sorted((NOD["up"] ^ ALL["up"]) | (NOD["down"] ^ ALL["down"])):
    print("    %-10s raw AUC max all %.0f / without %.0f | max |log2FC per 1,000| all %.2f / without %.2f"
          % (g, ALL["A"].loc[g].max(), NOD["A"].loc[g].max(), ALL["LN"].loc[g].abs().max(), NOD["LN"].loc[g].abs().max()))

rows = []
for g in sorted(ALL["up"] | ALL["down"] | NOD["up"] | NOD["down"]):
    d = lambda R: ("both" if g in R["both"] else "up" if g in R["up"] else "down" if g in R["down"] else "")
    rows.append({"gene": g, "all_cells": d(ALL), "without_scrublet_172": d(NOD), "in_the_143": g in the143,
                 "in_old_reduced_30": g in old_red,
                 **{"log2FC_per1000_" + c: ALL["LN"].loc[g, c] for c in NM}, "raw_AUC_max": ALL["A"].loc[g].max()})
pd.DataFrame(rows).to_csv("auc_rule_genes.csv", index=False)
print("\nwrote auc_rule_genes.csv (%d genes)" % len(rows))
