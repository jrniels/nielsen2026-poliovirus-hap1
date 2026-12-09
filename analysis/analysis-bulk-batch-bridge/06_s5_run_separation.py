"""Does the RUVs k = 1 correction remove the run separation in Figure S5's PCA (S5 A, B; author 10-29)?

Two views, the second independent of the first:
  1 S5's own PCA space: 's s5_F_values_20261028.csv (S5 A, B scores before and after the correction, re-estimated in S5's
     matrix: protein-coding, filterByExpr, TMM, log2(CPM + 1)). Read as given; not recomputed here.
  2 This folder's matrix: log2(CPM + 1) of the 8,483 expressed genes, centred, SVD, before and after score x loading.
For each: eta squared (share of a PC's variance explained by a factor) for run, genotype of the cells, treatment and time; and the
fairest test, because run is partly confounded with biology (every PVR KO library is in run 2): the distance between copies of one
lysate in PC1-PC2, as a fraction of the median distance between two libraries.

  python3 06_s5_run_separation.py | tee 06_s5_run_separation.out.txt
Deterministic.
"""
import os
import re

import numpy as np
import pandas as pd

MS = os.path.expanduser("~/Desktop/cameron lab/manuscript 2026")
D = os.path.join(MS, "to Craig/20261027 shared folder/for Craig 20261027 (shared folder)",
                 "bulk RNA-seq, Plasmidsaurus (raw counts, all 4 orders)", "combined - the manuscript's 80 samples")
S5F = os.path.join(MS, "figure work/bulk RNA-seq QC/data/s5_F_values_20261028.csv")
META = os.path.expanduser("~/Desktop/claude-bulk-rna-seq/sample_metadata.csv")
M = "final bulk rnaseq expt combined counts matrix"

lib = pd.read_csv(os.path.join(D, M + " - library sizes.csv")).set_index("sample")
S = list(lib.index)
meta = pd.read_csv(META).set_index("sample_id").reindex(S)
fac = pd.DataFrame({"run": lib["batch"], "genotype of cells": np.where(meta.recipient_genotype.notna(), meta.recipient_genotype,
                                                                        meta.sequenced_genotype),
                    "treatment": meta.treatment, "time": meta.timepoint.astype(str)}, index=S)
stem = pd.Series([re.sub(r"(?<=\d)[abc]$|_[abc]$", "", s) for s in S], index=S)
G = {k: list(v.index) for k, v in stem.groupby(stem) if len(v) > 1 and "untreated" not in k}


def eta2(y, f):
    y = np.asarray(y, float)
    return sum(len(g) * (g.mean() - y.mean()) ** 2 for _, g in pd.Series(y).groupby(np.asarray(f))) / ((y - y.mean()) ** 2).sum()


def report(name, P0, P1):
    print("\n%s" % name)
    print("   eta squared          PC1 before  PC1 after   PC2 before  PC2 after")
    for f in fac.columns:
        print("   %-18s   %8.2f   %8.2f     %8.2f   %8.2f" % (f, eta2(P0[:, 0], fac[f]), eta2(P1[:, 0], fac[f]),
                                                             eta2(P0[:, 1], fac[f]), eta2(P1[:, 1], fac[f])))
    for label, P in (("before", P0), ("after", P1)):
        Z = pd.DataFrame(P[:, :2], index=S)
        allpairs = [np.linalg.norm(Z.iloc[i] - Z.iloc[j]) for i in range(len(S)) for j in range(i + 1, len(S))]
        cross = [np.linalg.norm(Z.loc[a] - Z.loc[b]) for v in G.values() for i, a in enumerate(v) for b in v[i + 1:]
                 if fac.run[a] != fac.run[b]]
        print("   copies of one lysate across runs, PC1-PC2 distance / median distance between libraries, %s: median %.2f, max %.2f"
              % (label, np.median(cross) / np.median(allpairs), np.max(cross) / np.median(allpairs)))


# 1 S5's own space, 's values
f = pd.read_csv(S5F).set_index("library").loc[S]
report("1  S5's PCA (Chat C's s5_F_values_20261028.csv): PC1 %.1f%% -> %.1f%% of variance after"
       % (np.nan, f.var_PC1_after_pct.iloc[0]) if False else
       "1  S5's PCA (Chat C's s5_F_values_20261028.csv); after correction PC1 holds %.1f%%, PC2 %.1f%% of variance"
       % (f.var_PC1_after_pct.iloc[0], f.var_PC2_after_pct.iloc[0]),
       f[["PC1_before", "PC2_before"]].values, f[["PC1_after", "PC2_after"]].values)

# 2 this folder's matrix
counts = pd.read_csv(os.path.join(D, M + ".csv"), low_memory=False)
H = counts[~(counts.gene_id.astype(str).str.startswith("ERCC-") | (counts.gene_biotype == "transgene"))].set_index("gene_id")
C = H[S].astype(float)
Y = np.log2(C / lib["library_size_all_genes"] * 1e6 + 1)
E = (C >= 20).all(axis=1)
score = pd.read_csv("library_scores.csv", index_col=0)["score_vs_untreated"].loc[S]
load = pd.read_csv("ruvs_gene_loadings.csv", index_col=0)["loading_factor1"]
Y0 = Y[E]
Y1 = Y0 - np.outer(load.loc[Y0.index].values, score.values)


def pca(Ym):
    X = (Ym.T - Ym.T.mean()).values
    u, s, _ = np.linalg.svd(X, full_matrices=False)
    return u * s, s ** 2 / (s ** 2).sum()


P0, v0 = pca(Y0)
P1, v1 = pca(Y1)
report("2  this folder's matrix (8,483 expressed genes, log2(CPM + 1)); PC1 %.1f%% -> %.1f%%, PC2 %.1f%% -> %.1f%% of variance"
       % (100 * v0[0], 100 * v1[0], 100 * v0[1], 100 * v1[1]), P0, P1)
