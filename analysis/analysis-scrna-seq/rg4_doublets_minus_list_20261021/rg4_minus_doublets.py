#!/usr/bin/env python3
""": 's doublet check for the "−" gene list. scRNA-seq expt 3.
Cells: the >= 500-genes floor (17,476;../qc_floor_option3_20261012/expt3_cells_floor500.csv), with and without the 172 Scrublet-flagged.
Rule on FOUR conditions — mock, 30/0, 60/0, 60/30 guhcl (mock, 30, 60, 90 min; GuHCl-removed conditions dropped), as 's
fig2_BD_routes.py RESELECT: raw AUC >= 100 in any of the four; log2((AUC per 1,000 + 1)/(mock + 1)) >= 1 (induced) or <= -1 (reduced) in
any of 30, 60, 90 min. Run fresh over all protein-coding genes (excluding cells can admit genes outside any earlier list).
AUC as supp 01 / auc_rule.py: each gene's cells sorted, trapezoid, unit spacing.
  python3 rg4_minus_doublets.py | tee rg4_minus_doublets.out.txt
"""
import numpy as np, pandas as pd, anndata as ad
from scipy.integrate import trapezoid
MS = "./"
PCREF = "~/Desktop/cameron lab/fos 2025/paper figures/drafts/every cell x every protein coding gene.csv"
SHOW = ["mock", "30/0", "60/0", "60/30 guhcl"]; INF = SHOW[1:]
a = ad.read_h5ad(MS + "expt3.h5ad")
F = pd.read_csv("../qc_floor_option3_20261012/expt3_cells_floor500.csv"); assert (F.obs_name.values == a.obs_names.values).all()
floor = F.keep_floor500.values; dbl = a.obs["predicted_doublet"].astype(bool).values; cond = a.obs["condition"].astype(str).values
pc = set(pd.read_csv(PCREF, nrows=0, low_memory=False).columns.str.strip()); keepg = np.isin(a.var_names.to_numpy(), list(pc))
genes = a.var_names.to_numpy()[keepg]; X = a.layers["lognorm"][:, keepg]; X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
print("floored cells %d; Scrublet-flagged among them %d; protein-coding genes %d" % (floor.sum(), (floor & dbl).sum(), len(genes)))
def rule(mask):
    A, N = {}, {}
    for c in SHOW:
        m = np.sort(X[mask & (cond == c)], axis=0); A[c], N[c] = trapezoid(m, np.arange(m.shape[0]), axis=0), m.shape[0]
    A = pd.DataFrame(A, index=genes); PK = A.div(pd.Series(N)) * 1000
    LN = pd.DataFrame({c: np.log2((PK[c] + 1) / (PK["mock"] + 1)) for c in INF})
    fl = (A[SHOW] >= 100).any(axis=1)
    up, dn = set(A.index[fl & (LN >= 1).any(axis=1)]), set(A.index[fl & (LN <= -1).any(axis=1)])
    return {"up": up, "down": dn, "both": up & dn, "LN": LN, "A": A, "N": N}
ALL, NOD = rule(floor), rule(floor & ~dbl)
C = pd.read_csv(MS + "figure work/earliest responding genes/data/fig2_routes_gene_lists_20261021.csv")
c59 = set(C.gene[C.in_reselect])
for lab, Rr in (("floored cells", ALL), ("without the 172", NOD)):
    print("%-16s cells/condition %s | induced %d | reduced %d | both %s" % (lab, Rr["N"], len(Rr["up"]), len(Rr["down"]), sorted(Rr["both"]) or "none"))
print("baseline induced == Chat C's RESELECT 59: %s" % (ALL["up"] == c59))
for k, nm in (("up", "induced"), ("down", "reduced")):
    j, l = sorted(NOD[k] - ALL[k]), sorted(ALL[k] - NOD[k])
    print("%s %d -> %d | joins: %s | leaves: %s" % (nm, len(ALL[k]), len(NOD[k]), ", ".join(j) or "none", ", ".join(l) or "none"))
    for g in j + l:
        print("   %-10s peak |log2FC per 1,000| over 30/60/90 min: all %.3f, without %.3f | raw AUC max (four) all %.0f, without %.0f"
              % (g, ALL["LN"].loc[g].abs().max(), NOD["LN"].loc[g].abs().max(), ALL["A"].loc[g].max(), NOD["A"].loc[g].max()))
for g in ("FOS", "EGR1", "IER2", "JUN", "ARRDC3"):
    print("  %-6s in induced: all %s, without %s" % (g, g in ALL["up"], g in NOD["up"]))
pd.DataFrame([{"gene": g, "floored": ("both" if g in ALL["both"] else "up" if g in ALL["up"] else "down" if g in ALL["down"] else ""),
               "without_172": ("both" if g in NOD["both"] else "up" if g in NOD["up"] else "down" if g in NOD["down"] else ""),
               **{"peak_abs_log2FC_all": ALL["LN"].loc[g].abs().max(), "peak_abs_log2FC_without": NOD["LN"].loc[g].abs().max()}}
              for g in sorted(ALL["up"] | ALL["down"] | NOD["up"] | NOD["down"])]).to_csv("rg4_genes.csv", index=False)
