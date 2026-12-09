#!/usr/bin/env python3
""" step 6: does AUC per 1,000 cells (mean of log1p CP10k) fall with sequencing depth alone? The 6 h mock cells are thinned
(binomial, every molecule kept with the same probability) so each matches the host depth of a randomly drawn 6 h stock 1 cell,
then each of the 69 panel genes' AUC per 1,000 is recomputed. No biology changes, only depth. Input: rg61_per_cell_fig_x.csv.gz
(the per-cell denominator here is protein-coding host + PV UMIs; the figures' is every molecule, 4% more).
  ~/Library/jupyterlab-desktop/jlab_server/bin/python3 -I -W ignore 06_auc_depth_check.py | tee 06_auc_depth_check.out.txt
"""
import numpy as np, pandas as pd
D = pd.read_csv("rg61_per_cell_fig_x.csv.gz")
G = list(D.columns[D.columns.get_loc("score_ds_v2") + 1:])
mock, inf = D[D.collection == "6 h mock"], D[D.collection == "6 h"]
rng = np.random.default_rng(20261201)
target = rng.choice(inf.host_umis.values, size=len(mock), replace=True)
p = np.minimum(1.0, target / mock.host_umis.values)

def auc(M, tot):
    L = np.log1p(M / tot[:, None] * 1e4); n = len(L)
    return (L.sum(0) - (L.min(0) + L.max(0)) / 2) / n * 1000

M = mock[G].values; tot = (mock.host_umis + mock.pv_umis).values.astype(float)
full = auc(M, tot)
Mt = rng.binomial(M, p[:, None]); rest = rng.binomial((tot - M.sum(1)).astype(np.int64), p)
thin = auc(Mt, (Mt.sum(1) + rest).astype(float))
lf = np.log2((thin + 1) / (full + 1))
print("6 h mock cells: median host UMIs %d -> thinned to the 6 h cells' depths (median %d)" % (mock.host_umis.median(), np.median(target)))
print("log2 change in AUC per 1,000 from depth alone, %d panel genes: median %.3f, range %.3f to %.3f" % (len(G), np.median(lf), lf.min(), lf.max()))
print("for comparison, the unmatched 6 h AUC log2 fold vs matched mock over the same genes (RG61's first v2): median %.3f" %
      np.median(pd.read_csv("rg61_6h_auc_limma_all_genes.csv", index_col=0).loc[G, "log2fc"]))
