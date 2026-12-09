#!/usr/bin/env python3
# copy, made by 00_make_scripts.py from../rg61_fig_x_20261201/07_depth_matched_auc.py (md5 1a7310d3be3a060dae765cc108113df2)
""" step 1: depth-matched 6 h AUC per 1,000 cells. found the 6 h AUC biased low by depth (06_auc_depth_check.py): the 6 h
cells carry about a quarter of the mock's molecules, and mean log1p CP10k falls as counts thin. Here BOTH groups are thinned to one
common depth before the AUC is taken.
Cells and normalisation as / the expt 1 tables: Cell Ranger h5s (expt1 h5 files to share/), total UMIs < 70,000 and mtRNA < 10%;
mock_hyd_a, mock_hyd_c, PV-UnaG_hiMOI_Hyd_A-C. log1p CP10k over each cell's total over ALL molecules (every gene + PV_genome), so the
thinning is on that total: every molecule of a cell is kept with probability D / total. Cells below D are dropped (cannot be thinned up).
D (primary) = the 5th percentile of the 6 h cells' totals; sensitivity at the 1st and 10th. Each depth: 20 thinning draws, AUC averaged.
Checked first: the unthinned AUC per 1,000 reproduces 's table.
  ~/Library/jupyterlab-desktop/jlab_server/bin/python3 -I -W ignore 07_depth_matched_auc.py | tee 07_depth_matched_auc.out.txt
"""
import os
import numpy as np, pandas as pd, scanpy as sc, scipy.sparse as sp
MT = int(os.environ["MT_MAX"])  #

E1 = "~/Desktop/cameron lab/scRNA-seq/seurat markdown & analysis/h5 files to share/expt1 h5 files/"
SC = "./analysis/analysis-scrna-seq/"
SAMPLES = ["mock_hyd_a", "mock_hyd_c", "PV-UnaG_hiMOI_Hyd_A", "PV-UnaG_hiMOI_Hyd_B", "PV-UnaG_hiMOI_Hyd_C"]
CELLS = {10: {"mock_hyd_a": 993, "mock_hyd_c": 1451, "PV-UnaG_hiMOI_Hyd_A": 998, "PV-UnaG_hiMOI_Hyd_B": 1270, "PV-UnaG_hiMOI_Hyd_C": 1140},
         20: {"mock_hyd_a": 996, "mock_hyd_c": 1456, "PV-UnaG_hiMOI_Hyd_A": 1451, "PV-UnaG_hiMOI_Hyd_B": 1816, "PV-UnaG_hiMOI_Hyd_C": 1573}}[MT]  #
X, TOT, V = {}, {}, None
for s in SAMPLES:
    a = sc.read_10x_h5(E1 + s + ".h5"); a.var_names_make_unique()
    M = sp.csr_matrix(a.X).astype(np.int64); v = np.array(a.var_names)
    tot = np.asarray(M.sum(1)).ravel(); mt = np.asarray(M[:, np.char.startswith(v.astype(str), "MT-")].sum(1)).ravel() / tot * 100
    k = (tot < 70000) & (mt < MT); assert k.sum() == CELLS[s], (s, k.sum())
    X[s], TOT[s] = M[k], tot[k]
    assert V is None or (V == v).all(); V = v
ref = pd.read_csv(os.environ["RC49_E1"], index_col=0)  #
gi = pd.Index(V).get_indexer(ref.index); assert (gi >= 0).all()

def auc(M, tot):
    L = M.multiply(1e4 / tot[:, None]).tocsr(); L.data = np.log1p(L.data)
    n = L.shape[0]; s = np.asarray(L.sum(0)).ravel()
    mx = np.asarray(L.max(0).toarray()).ravel(); mn = np.asarray(L.min(0).toarray()).ravel()
    return (s - (mn + mx) / 2) / n * 1000

full = pd.DataFrame({s: auc(X[s], TOT[s].astype(float))[gi] for s in SAMPLES}, index=ref.index)
d = ((full - ref[SAMPLES]).abs() / np.maximum(1, ref[SAMPLES])).max().max()
print("unthinned AUC per 1,000 vs RC49's table (18,902 genes + PV_genome, 5 samples): max relative |diff| %.1e" % d)
assert d < 1e-4

t6 = np.concatenate([TOT[s] for s in SAMPLES[2:]]); tm = np.concatenate([TOT[s] for s in SAMPLES[:2]])
print("total molecules per cell, median: 6 h mock %d, 6 h %d" % (np.median(tm), np.median(t6)))

def thinned(D, seed):
    rng = np.random.default_rng(seed); out, kept = {}, {}
    for s in SAMPLES:
        k = TOT[s] >= D; M = X[s][k].tocoo(); p = D / TOT[s][k]
        Mt = sp.csr_matrix((rng.binomial(M.data, p[M.row]), (M.row, M.col)), shape=M.shape); Mt.eliminate_zeros()
        out[s] = auc(Mt, np.asarray(Mt.sum(1)).ravel().astype(float))[gi]; kept[s] = int(k.sum())
    return pd.DataFrame(out, index=ref.index), kept

R = 20                                          # thinning draws averaged per depth: one draw is noisy (PTGS2 2.56 vs 3.11 by seed)
G6 = ["PTGS2", "EZR", "ATF3", "RHOB", "GDF15", "CDKN1A"]
lf = lambda A: np.log2(A[SAMPLES[2:]] + 1).mean(1) - np.log2(A[SAMPLES[:2]] + 1).mean(1)
runs, spread = {}, {}
for lab, q in (("p5", 5), ("p1", 1), ("p10", 10)):
    D = int(np.percentile(t6, q)); acc = None; draws = []
    for r in range(R):
        A, kept = thinned(D, 20261201 + r); acc = A if acc is None else acc + A; draws.append(lf(A).loc[G6])
    runs[lab] = acc / R; spread[lab] = pd.concat(draws, axis=1).std(axis=1)
    print("%-4s D = %5d molecules per cell; cells kept %s" % (lab, D, kept))
    runs[lab].round(5).to_csv("rg65_auc_per1000_depth_matched_%s.csv" % lab)
cmp = pd.DataFrame({"unthinned": lf(full)} | {k + " (mean of %d)" % R: lf(v) for k, v in runs.items()})
cmp["sd of one draw, p5"] = spread["p5"]
print("\n6 h log2 FC vs matched mock, Fig 6 C-E genes (AUC averaged over draws, then the fold):\n" + cmp.loc[G6].round(3).to_string())
det = (full[SAMPLES] >= 5).sum(1) >= 2; det &= full.index != "PV_genome"
print("\nmedian over %d detected genes: " % det.sum() + ", ".join("%s %.3f" % (k, v[det].median()) for k, v in cmp.items() if "sd" not in k))
pv = {s: (X[s][:, list(V).index("PV_genome")].toarray().ravel() / TOT[s]) for s in SAMPLES[2:]}
print("PV_genome share of each 6 h cell's molecules: median %.1f%%; log2(1 - share) %.3f" % (
      100 * np.median(np.concatenate(list(pv.values()))), np.log2(1 - np.median(np.concatenate(list(pv.values()))))))
print("wrote rg65_auc_per1000_depth_matched_{p5,p1,p10}.csv")
