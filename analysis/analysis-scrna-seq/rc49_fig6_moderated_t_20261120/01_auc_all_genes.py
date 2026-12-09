#!/usr/bin/env python3
""" step 1: per-sample AUC per 1,000 cells for every gene, the input to the moderated t (02_limma.R).
Fig 3's AUC (sorted values, trapezoid, unit spacing) equals sum - (min + max) / 2 exactly, so no sort is needed; checked against
's eight genes. Expt 3: expt3.h5ad lognorm, >= 500-genes floor, all 12 samples. Expt 1: the 10% normalized tables, hydantoin
arm (mock_hyd_a/b/c, PV-UnaG_hiMOI_Hyd_A/B/C).
  ~/Library/jupyterlab-desktop/jlab_server/bin/python3 01_auc_all_genes.py | tee 01_auc_all_genes.out.txt
"""
import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp

MS = "./"
SC = "./analysis/analysis-scrna-seq/"


def auc(M):
    """cells x genes -> AUC per 1,000 cells per gene; identical to trapezoid(sort(M), arange(n)) / n * 1000."""
    n = M.shape[0]
    s = np.asarray(M.sum(axis=0)).ravel()
    mx = np.asarray(M.max(axis=0).toarray() if sp.issparse(M) else M.max(axis=0)).ravel()
    mn = np.asarray(M.min(axis=0).toarray() if sp.issparse(M) else M.min(axis=0)).ravel()
    return (s - (mn + mx) / 2) / n * 1000, n


# expt 3
a = ad.read_h5ad(MS + "expt3.h5ad")
keep = pd.read_csv(SC + "qc_floor_option3_20261012/expt3_cells_floor500.csv").keep_floor500.values
scol = [c for c in a.obs.columns if a.obs[c].astype(str).eq("mock_A").any()][0]
samp = a.obs[scol].astype(str).values
X = a.layers["lognorm"]; X = (X.tocsr() if sp.issparse(X) else X).astype(np.float64)   # float64: the layer is float32
E3, N3 = {}, {}
for s in sorted(set(samp[keep])):
    E3[s], N3[s] = auc(X[keep & (samp == s)])
E3 = pd.DataFrame(E3, index=a.var_names)
print("expt 3: %d genes x %d samples; cells %s" % (E3.shape[0], E3.shape[1], N3))

# expt 1, streamed: the wide tables are gene x cell, columns '<sample> <barcode>'
E1, N1 = {}, {}
for name in ("mock_hydantoin", "PV-UnaG_MOI1_hydantoin"):
    path = SC + "expt1_per_cell_tables_20261025/expt1_full_normalized_%s.csv.gz" % name
    head = pd.read_csv(path, nrows=0).columns[1:]
    lab = np.array([c.split(" ")[0] for c in head]); idx = {s: np.where(lab == s)[0] for s in dict.fromkeys(lab)}
    parts = {s: [] for s in idx}; genes = []
    for ch in pd.read_csv(path, chunksize=4000, index_col=0, dtype={c: np.float64 for c in head}):
        genes += list(ch.index); V = ch.values
        for s, ii in idx.items():
            parts[s].append(auc(V[:, ii].T)[0])
    for s, ii in idx.items():
        E1[s] = pd.Series(np.concatenate(parts[s]), index=genes); N1[s] = len(ii)
E1 = pd.DataFrame(E1)
print("expt 1: %d genes x %d samples; cells %s" % (E1.shape[0], E1.shape[1], N1))

# check against (eight genes, its own sort-based code)
r = pd.read_csv(SC + "rc47_fig6_auc_20261120/rc47_fig6_auc_per1000.csv")
r = r[r.cell_filter.isin([">=500 genes", "mtRNA <= 10%"])]
d = max(abs(float((E3 if x.experiment == "Expt3" else E1).loc[x.gene, x["sample"]]) - x.auc_per_1000) / max(1.0, x.auc_per_1000)
        for _, x in r.iterrows())
print("max relative |diff| vs RC47's AUC per 1,000 (CSV rounded to 4 dp; RC47's expt 3 ran in float32): %.1e" % d)
assert d < 1e-4, "does not match RC47"   # the reference is rounded to 4 dp
E3.round(5).to_csv("auc_per1000_all_genes_expt3.csv"); E1.round(5).to_csv("auc_per1000_all_genes_expt1.csv")
print("wrote auc_per1000_all_genes_expt3.csv, auc_per1000_all_genes_expt1.csv")
