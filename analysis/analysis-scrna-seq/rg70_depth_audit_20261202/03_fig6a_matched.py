#!/usr/bin/env python3
""" step 3: Fig 6A, the scaled per-cell distributions of FOS, JUN, EGR1 and IER2 in Mock, 60, 6 h mock and 6 h.
The 6 h cells carry about a third of the 6 h mock's molecules (step 1), so the 6 h mock-vs-6 h comparison is depth-matched with
's thinning: every molecule of a 6 h or 6 h-mock cell kept with probability D / its total, D = 1,252 (the 5th percentile of the
6 h cells' totals, as / Fig 6 C-E); cells below D dropped. The per-cell values for are ONE draw (a cell's value cannot
be averaged over draws without smoothing its distribution); the summaries below are means over 20 draws, with D at p1/p10 too.
Mock and 60 (expt 3, depths within 1%) are left as placed.
Checked first: the unthinned 6 h values reproduce the placed 'Fig 6A cells' sheet.
  ~/Library/jupyterlab-desktop/jlab_server/bin/python3 -I -W ignore 03_fig6a_matched.py | tee 03_fig6a_matched.out.txt
"""
import numpy as np, pandas as pd, scanpy as sc, scipy.sparse as sp, openpyxl

E1 = "~/Desktop/cameron lab/scRNA-seq/seurat markdown & analysis/h5 files to share/expt1 h5 files/"
WB = ("~/Library/CloudStorage/OneDrive2-UniversityofNorthCarolinaatChapelHill/Nielsen 2026 current figures/"
      "Figure 06/data curated for craig/Figure 6-8 data - 6 h mock added.xlsx")
G = ["FOS", "JUN", "EGR1", "IER2"]
CELLS = {"mock_hyd_a": 993, "mock_hyd_c": 1451, "PV-UnaG_hiMOI_Hyd_A": 998, "PV-UnaG_hiMOI_Hyd_B": 1270, "PV-UnaG_hiMOI_Hyd_C": 1140}
COND = lambda s: "6 h mock" if s.startswith("mock") else "6 h"

ws = openpyxl.load_workbook(WB, read_only=True, data_only=True)["Fig 6A cells"]
rows = list(ws.iter_rows(values_only=True)); placed = pd.DataFrame(rows[1:], columns=rows[0])
print("placed 'Fig 6A cells': %d cells %s" % (len(placed), placed.Condition.value_counts().to_dict()))

X, TOT, BC = {}, {}, {}
for s, n in CELLS.items():
    b = sc.read_10x_h5(E1 + s + ".h5"); b.var_names_make_unique()
    M = sp.csr_matrix(b.X).astype(np.int64); v = pd.Index(b.var_names)
    tot = np.asarray(M.sum(1)).ravel(); mt = np.asarray(M[:, v.str.startswith("MT-")].sum(1)).ravel() / tot * 100
    kk = (tot < 70000) & (mt < 10); assert kk.sum() == n
    X[s] = M[kk]; TOT[s] = tot[kk]; BC[s] = b.obs_names[kk].values
    gi = v.get_indexer(G); assert (gi >= 0).all()
    X[s + "_genes"] = gi

def logcp(M, tot, gi):
    return np.log1p(M[:, gi].toarray() / tot[:, None] * 1e4)

# reproduce the placed 6 h and 6 h mock values
dmax = 0
for s in CELLS:
    p = placed[placed.Sample == s].set_index("Cell barcode")[G].astype(float)
    mine = pd.DataFrame(logcp(X[s], TOT[s].astype(float), X[s + "_genes"]), index=BC[s], columns=G)
    assert set(p.index) == set(mine.index), s
    dmax = max(dmax, (p - mine.loc[p.index]).abs().max().max())
print("unthinned 6 h / 6 h mock per-cell values vs the placed sheet: max |diff| %.1e (sheet rounded to 6 significant figures)" % dmax)
assert dmax < 1e-4

def thin(D, seed):
    rng = np.random.default_rng(seed); out = []
    for s in CELLS:
        k = TOT[s] >= D; M = X[s][k].tocoo(); p = D / TOT[s][k]
        Mt = sp.csr_matrix((rng.binomial(M.data, p[M.row]), (M.row, M.col)), shape=M.shape)
        t = np.asarray(Mt.sum(1)).ravel().astype(float)
        out.append(pd.DataFrame(logcp(Mt.tocsr(), t, X[s + "_genes"]), columns=G).assign(
            Condition=COND(s), Sample=s, **{"Cell barcode": BC[s][k], "total molecules after thinning": t.astype(int)}))
    return pd.concat(out, ignore_index=True)

def summ(df):
    g = df.groupby("Condition")[G]
    return pd.concat({"% cells expressing": g.agg(lambda x: (x > 0).mean() * 100), "mean ln(1 + CP10k)": g.mean()}, axis=1)

unth = pd.concat([pd.DataFrame(logcp(X[s], TOT[s].astype(float), X[s + "_genes"]), columns=G).assign(Condition=COND(s))
                  for s in CELLS], ignore_index=True)
t6 = np.concatenate([TOT[s] for s in CELLS if not s.startswith("mock")])
res = {"placed (unthinned)": summ(unth)}
for lab, q in (("p5", 5), ("p1", 1), ("p10", 10)):
    D = int(np.percentile(t6, q)); acc = None
    for r in range(20):
        sm = summ(thin(D, 20261202 + r)); acc = sm if acc is None else acc + sm
    res["%s, D = %d (mean of 20)" % (lab, D)] = acc / 20
    print("%s: D = %d molecules per cell" % (lab, D))
tab = pd.concat(res, axis=0).round(3)
print("\nFig 6A genes, 6 h mock vs 6 h:\n" + tab.to_string())
diff = pd.concat({k: v.xs("6 h") - v.xs("6 h mock") for k, v in res.items()}, axis=0).round(3)
print("\n6 h minus 6 h mock (% points; mean ln(1 + CP10k)):\n" + diff.to_string())
tab.to_csv("rg70_fig6a_summary_6h_vs_6h_mock.csv")

# per-cell values for: Mock and 60 as placed; 6 h mock and 6 h one draw at D = p5
D5 = int(np.percentile(t6, 5)); one = thin(D5, 20261202)
e3 = placed[placed.Condition.isin(["Mock", "60"])].copy()
e3["depth matched"] = "no (expt 3, depths within 1%)"; e3["total molecules after thinning"] = np.nan
one["depth matched"] = "yes, thinned to %d molecules (RG65 p5), seed 20261202, one draw" % D5
cols = ["Condition", "Sample", "Cell barcode"] + G + ["depth matched", "total molecules after thinning"]
outp = pd.concat([e3[cols], one[cols]], ignore_index=True)
for g in G: outp[g] = outp[g].astype(float).round(6)
outp.to_csv("rg70_fig6a_cells_depth_matched.csv", index=False)
print("\nper-cell file: %d cells %s" % (len(outp), outp.Condition.value_counts().reindex(["Mock", "60", "6 h mock", "6 h"]).to_dict()))
print("one UMI at D = %d is ln(1 + 10,000 / %d) = %.2f; two UMIs %.2f (the matched 6 h values are coarse steps)" %
      (D5, D5, np.log1p(1e4 / D5), np.log1p(2e4 / D5)))
print("wrote rg70_fig6a_cells_depth_matched.csv, rg70_fig6a_summary_6h_vs_6h_mock.csv")
