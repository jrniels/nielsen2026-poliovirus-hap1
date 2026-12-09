#!/usr/bin/env python3
"""C10. Scrublet and per-cell PV share for expt 3 at < 20% mt, for Fig 2.3 A (S1 A)
and Fig 2.4 (S2). Method as the notebook's cell 10 ( scrublet_thresholds.py): per sample, raw counts of the cells
passing < 70,000 UMIs and the mt cut (before the >= 500-genes floor), scr.Scrublet(X, expected_doublet_rate=0.06),
scrub_doublets defaults, scrublet 0.2.3.
Check first: the same code on the < 10% cells must give supp_scqc_cells.csv's 17,517 scores and 172 calls.
Usage: scrublet_mt20.py <per_sample_outs dir> <supp_scqc_cells.csv> <out dir>"""
import sys, os, h5py, numpy as np, pandas as pd, scipy.sparse as sp, scrublet as scr, importlib.metadata as md
SRC, OLD, OUT = sys.argv[1:4]
S = ["30_0_A", "30_0_B", "60_0_A", "60_0_B", "60_30_GuHCl_A", "60_30_GuHCl_B", "60_30_medium_A", "60_30_medium_B",
     "60_60_medium_A", "60_60_medium_B", "mock_A", "mock_B"]
def read(s):
    with h5py.File(os.path.join(SRC, s, "count", "sample_filtered_feature_bc_matrix.h5"), "r") as f:
        g = f["matrix"]; sh = tuple(g["shape"][:])
        X = sp.csc_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=sh).T.tocsr()
        bc = [b.decode() for b in g["barcodes"][:]]
        names = np.array([n.decode() for n in g["features"]["name"][:]]); ft = np.array([t.decode() for t in g["features"]["feature_type"][:]])
    ge = ft == "Gene Expression"
    return X[:, ge].astype(np.float32), bc, names[ge]
old = pd.read_csv(OLD)
print("scrublet", md.version("scrublet"), "| numpy", np.__version__, "| sklearn", md.version("scikit-learn"))
rows = []
for cut in (10, 20):
    for s in S:
        X, bc, names = read(s)
        tot = np.asarray(X.sum(1)).ravel(); ng = np.diff(X.indptr)
        mt = np.asarray(X[:, np.char.startswith(names.astype(str), "MT-")].sum(1)).ravel(); pct = 100 * mt / tot
        pv = np.asarray(X[:, names == "PV_genome"].sum(1)).ravel()
        k = (tot < 70000) & (pct < cut)
        sb = scr.Scrublet(X[k].toarray(), expected_doublet_rate=0.06)
        sc_, cl = sb.scrub_doublets(verbose=False)
        d = pd.DataFrame({"cut": cut, "sample_id": s, "barcode": np.array(bc)[k], "total_counts": tot[k], "n_genes_by_counts": ng[k],
                          "pct_counts_mt": pct[k], "doublet_score": sc_, "predicted_doublet": cl, "threshold": sb.threshold_,
                          "PV_umis": pv[k], "PV_share": pv[k] / tot[k]})
        rows.append(d)
        print("  <%d%% %-15s cells %4d | threshold %.3f | flagged %d" % (cut, s, k.sum(), sb.threshold_, cl.sum()))
R = pd.concat(rows, ignore_index=True)
# check at 10%: supp_scqc_cells.csv (sample names there are 'cond a/b'; match on barcode within sample order)
t = R[R.cut == 10].reset_index(drop=True)
assert len(t) == len(old) == 17517
m = old.merge(t, on="barcode", suffixes=("_old", ""), how="inner")
dup = old.barcode.duplicated().sum()
print("10%% check: %d rows, barcodes duplicated across samples in the old table: %d" % (len(m), dup))
if dup == 0:
    print("  max |score diff| %.2e | calls identical: %s | flagged %d (old %d) | PV share max diff %.1e"
          % (np.abs(m.doublet_score_old - m.doublet_score).max(), bool((m.predicted_doublet_old == m.predicted_doublet).all()),
             m.predicted_doublet.sum(), old.predicted_doublet.sum(), np.abs(m.PV_share_old - m.PV_share).max()))
R.to_csv(os.path.join(OUT, "expt3_scrublet_pvshare_mt10_mt20.csv.gz"), index=False)
a, b = R[R.cut == 10], R[R.cut == 20]
k10 = set(a.sample_id + "|" + a.barcode); b = b.assign(in10=(b.sample_id + "|" + b.barcode).isin(k10))
j = b[b.in10].merge(a, on=["sample_id", "barcode"], suffixes=("", "_10"))
print("20%%: %d cells (%d added) | flagged %d (added cells flagged %d) | shared cells: calls changed %d, max |score diff| %.3f"
      % (len(b), (~b.in10).sum(), b.predicted_doublet.sum(), b[~b.in10].predicted_doublet.sum(),
         (j.predicted_doublet != j.predicted_doublet_10).sum(), np.abs(j.doublet_score - j.doublet_score_10).max()))
fl = b.n_genes_by_counts >= 500
print("20%% with the >= 500-genes floor: %d cells; flagged among them %d" % (fl.sum(), b[fl].predicted_doublet.sum()))
