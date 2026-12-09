"""The corrected full matrix for collaborator.

Genes: the 13,568 host genes with at least one read in every one of the 80 libraries. That set holds all 12 figure genes.
Genes with a zero anywhere are left out: their log2(CPM + 1) sits at the floor, and subtracting score x loading there gives
negative values in 13% of cells.
  corrected log2(CPM + 1) = log2(CPM + 1) - score x loading
  score = library_scores.csv score_vs_untreated (01_bridge_check.py) -> ruvs_library_scores.csv (library, run, score)
  loading = ruvs_gene_loadings.csv loading_factor1 (01_bridge_check.py) -> a column of the matrix

  python3 07_corrected_matrix.py | tee 07_corrected_matrix.out.txt
Writes bulk_log2cpm_ruvs_corrected.csv (gene_id, gene_name, gene_biotype, loading, then one column per library, 6 dp) and
ruvs_library_scores.csv. Deterministic.
"""
import os

import numpy as np
import pandas as pd

MS = os.path.expanduser("~/Desktop/cameron lab/manuscript 2026")
D = os.path.join(MS, "to Craig/20261027 shared folder/for Craig 20261027 (shared folder)",
                 "bulk RNA-seq, Plasmidsaurus (raw counts, all 4 orders)", "combined - the manuscript's 80 samples")
M = "final bulk rnaseq expt combined counts matrix"
PANEL = ["FOS", "FOSB", "JUN", "JUNB", "EGR1", "EGR2", "EGR3", "IER2", "KLF2", "KLF6", "ATF3", "CCN1"]

lib = pd.read_csv(os.path.join(D, M + " - library sizes.csv")).set_index("sample")
S = list(lib.index)
counts = pd.read_csv(os.path.join(D, M + ".csv"), low_memory=False)
H = counts[~(counts.gene_id.astype(str).str.startswith("ERCC-") | (counts.gene_biotype == "transgene"))].set_index("gene_id")
C = H[S].astype(float)
keep = (C > 0).all(axis=1)
Y = np.log2(C[keep] / lib["library_size_all_genes"] * 1e6 + 1)
score = pd.read_csv("library_scores.csv", index_col=0)["score_vs_untreated"].loc[S].round(6)
load = pd.read_csv("ruvs_gene_loadings.csv", index_col=0)["loading_factor1"].loc[Y.index].round(6)
Yc = Y - np.outer(load.values, score.values)
print("genes with a read in every library: %d of %d host genes; libraries %d (JXW36Q %d, QL68PM %d)"
      % (keep.sum(), len(C), len(S), (lib.batch == "JXW36Q").sum(), (lib.batch == "QL68PM").sum()))
assert set(PANEL) <= set(H.loc[keep[keep].index, "gene_name"]), "every figure gene must be in the matrix"

out = pd.concat([H.loc[Y.index, ["gene_name", "gene_biotype"]], load.rename("loading"), Yc.round(6)], axis=1)
out.to_csv("bulk_log2cpm_ruvs_corrected.csv")
pd.DataFrame({"run": lib["batch"], "score": score}).rename_axis("library").to_csv("ruvs_library_scores.csv")

# checks
fig = pd.read_csv("bulk_values_ruvs_corrected.csv")
back = pd.read_csv("bulk_log2cpm_ruvs_corrected.csv", index_col=0)
names = back.set_index("gene_name")
d = max(abs(names.loc[g, s] - v) for g, s, v in zip(fig.gene, fig.library, fig.log2_CPM_plus_1_corrected))
print("figure genes: the matrix equals bulk_values_ruvs_corrected.csv to %.1e (960 values)" % d)
sc = pd.read_csv("ruvs_library_scores.csv", index_col=0)["score"]
re_ = Y.values - np.outer(back["loading"].values, sc.loc[S].values)
print("recomputed from the published files (log2(CPM + 1) - score x loading): max difference %.1e"
      % np.abs(re_ - back[S].values).max())
neg = back[S] < 0
cn = C.loc[back.index, S].values[neg.values]
print("corrected values below 0: %d of %d cells (%.2f%%), in %d genes; those cells hold %.2f to %.0f reads (median %.1f; the provider's counts are fractional estimates)"
      % (neg.values.sum(), neg.size, 100 * neg.values.mean(), neg.any(axis=1).sum(), cn.min(), cn.max(), np.median(cn)))
print("size: %.1f MB" % (os.path.getsize("bulk_log2cpm_ruvs_corrected.csv") / 1e6))
