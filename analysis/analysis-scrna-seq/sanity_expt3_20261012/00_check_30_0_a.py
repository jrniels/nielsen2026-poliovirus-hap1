#!/usr/bin/env python3
"""Early check on the first Sanity sample (30_0_a): Sanity's per-cell values should track expt3.h5ad's lognorm
for the same barcodes (column order = h5 order). Catches a cell-mapping error before the fits."""
import pandas as pd, numpy as np, scanpy as sc, anndata as ad
from scipy.stats import spearmanr
G = ["FOS", "EGR1", "IER2", "PV_genome", "ACTB", "MALAT1"]
L = pd.read_csv("sanity_out/30_0_a/log_transcription_quotients.txt" + ("" if __import__("os").path.exists(
    "sanity_out/30_0_a/log_transcription_quotients.txt") else ".gz"), sep="\t", index_col=0)
L = L[~L.index.duplicated()].loc[G]
bc = sc.read_10x_h5("~/Desktop/cameron lab/scRNA-seq/txg-macos-v1.3.1/per_sample_outs/30_0_A/count/"
                    "sample_filtered_feature_bc_matrix.h5").obs_names
S = pd.DataFrame(L.T.values, index=bc, columns=G)
a = ad.read_h5ad("./expt3.h5ad")
a = a[a.obs.sample_id == "30_0_A"]
shared = S.index.intersection(a.obs_names)
print("cells: Sanity %d, expt3.h5ad (after QC) %d, shared %d" % (len(S), a.n_obs, len(shared)))
X = a[shared, G].layers["lognorm"]; X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
for j, g in enumerate(G):
    print("  %-9s Spearman(Sanity, lognorm) %.3f" % (g, spearmanr(S.loc[shared, g], X[:, j])[0]))
# shuffled control: a mapping error would look like this
rng = np.random.default_rng(0)
print("  control, FOS with barcodes shuffled: %.3f" % spearmanr(S.loc[shared, "FOS"].values[rng.permutation(len(shared))], X[:, 0])[0])
