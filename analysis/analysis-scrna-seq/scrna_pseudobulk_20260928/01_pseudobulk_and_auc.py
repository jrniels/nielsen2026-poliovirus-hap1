#!/usr/bin/env python3
"""
Expt 3 scRNA-seq: a conventional count pseudobulk, and the AUC filter recomputed for every gene, so the two hit
lists can be compared (02_edger.R, 03_compare.py).

Written 2026-09-28 (Chicago) by Claude at author's request, while drafting the reply to the 
reviewer's first response ("why AUC rather than a pseudo-bulk mean?"). Question: does the AUC hit list find what
a pseudobulk analysis of the same cells finds, and more?

PSEUDOBULK: raw UMI counts (layers["counts"]) summed over the QC-passing cells of each of the 12 samples
(6 conditions x replicates A/B). This is the standard pseudobulk input for edgeR/DESeq2 (sum, not mean).

AUC: recomputed exactly as the published filter (AUC filter direction/data/supp_auc_direction.py) but
by the closed form: the trapezoid over sorted per-cell values with unit spacing equals sum - (min + max) / 2, so no
sort is needed. Checked here against that script's per-gene table (every AUC, every per-1,000 AUC) and against its
counts (267 hits: 225 induced, 39 reduced, 3 both; 142 of the 228 induced pass per 1,000 cells).

  python3 01_pseudobulk_and_auc.py | tee 01_pseudobulk_and_auc.out.txt
Needs anndata, numpy, pandas, scipy. Deterministic.
"""
import os

import anndata as ad
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
MS = "~/Desktop/cameron lab/manuscript 2026"
H5 = os.path.join(MS, "expt3.h5ad")
S1 = os.path.join(MS, "figure work", "AUC filter direction", "data",
                  "supp_auc_direction_genes.csv")
PCREF = "~/Desktop/cameron lab/fos 2025/paper figures/drafts/every cell x every protein coding gene.csv"
ORDER = ["mock", "30/0", "60/0", "60/30 guhcl", "60/30 medium", "60/60 medium"]
NAME = dict(zip(ORDER, ["Mock", "30 min", "60 min", "90 min", "60 + 30 min", "60 + 60 min"]))
NM = ORDER[1:]

a = ad.read_h5ad(H5, backed="r")
obs = a.obs[["condition", "sample_id"]].astype(str)
genes = a.var_names.astype(str)
C = a.layers["counts"].tocsr()
X = a.layers["lognorm"].tocsr()
print("cells %d, genes %d" % a.shape)

# ---------------------------------------------------------------- pseudobulk: sum raw counts per sample
samples = sorted(obs.sample_id.unique(), key=lambda s: (ORDER.index(obs.loc[obs.sample_id == s, "condition"].iloc[0]), s))
PB = pd.DataFrame({s: np.asarray(C[(obs.sample_id == s).values].sum(axis=0)).ravel() for s in samples}, index=genes)
assert np.allclose(PB.values, np.round(PB.values)), "counts layer is not integer"
PB = PB.round().astype(np.int64)
st = pd.DataFrame({"sample_id": samples,
                   "condition": [obs.loc[obs.sample_id == s, "condition"].iloc[0] for s in samples],
                   "cells": [int((obs.sample_id == s).sum()) for s in samples],
                   "library_size": PB.sum(axis=0).values})
st["condition_name"] = st.condition.map(NAME)
st["replicate"] = st.sample_id.str[-1]
assert len(st) == 12 and (st.groupby("condition").size() == 2).all()
PB.to_csv(os.path.join(HERE, "pseudobulk_counts.csv"))
st.to_csv(os.path.join(HERE, "pseudobulk_samples.csv"), index=False)
print(st.to_string(index=False))

# ---------------------------------------------------------------- AUC per condition, every gene, closed form
A, N = {}, {}
for c in ORDER:
    m = X[(obs.condition == c).values].astype(np.float64)
    s = np.asarray(m.sum(axis=0)).ravel()
    mx = np.asarray(m.max(axis=0).todense()).ravel()
    mn = np.asarray(m.min(axis=0).todense()).ravel()
    A[c], N[c] = s - (mn + mx) / 2, m.shape[0]
A = pd.DataFrame(A, index=genes)[ORDER]
PERK = pd.DataFrame({c: A[c] / N[c] * 1000 for c in ORDER})
L = pd.DataFrame({c: np.log2((A[c] + 1) / (A["mock"] + 1)) for c in NM})
LN = pd.DataFrame({c: np.log2((PERK[c] + 1) / (PERK["mock"] + 1)) for c in NM})

pc = set(pd.read_csv(PCREF, nrows=0, low_memory=False).columns.str.strip())
is_pc = A.index.isin(pc)
floor = (A >= 100).any(axis=1)
hits = A.index[(L.abs() >= 1).any(axis=1) & floor & is_pc]
up, dn = hits[(L.loc[hits] >= 1).any(axis=1)], hits[(L.loc[hits] <= -1).any(axis=1)]
both = up.intersection(dn)
induced228 = up                                   # 225 induced + 3 both, the list carried into modelling
kept142 = induced228[(LN.loc[induced228] >= 1).any(axis=1)]
print("\nAUC filter recomputed: %d hits (induced %d, reduced %d, both %d); induced incl. both %d; per 1,000 cells %d"
      % (len(hits), len(up) - len(both), len(dn) - len(both), len(both), len(induced228), len(kept142)))
assert (len(hits), len(up) - len(both), len(dn) - len(both), len(both)) == (267, 225, 39, 3)
assert len(induced228) == 228 and len(kept142) == 142

# check against the published script's own table, value by value
ref = pd.read_csv(S1).set_index("gene")
assert set(ref.index) == set(hits)
dA = max(float((A.loc[ref.index, c] - ref["AUC_" + c]).abs().max()) for c in ORDER)
dP = max(float((PERK.loc[ref.index, c] - ref["AUCper1000_" + c]).abs().max()) for c in ORDER)
# the table is rounded to 0.1 (AUC) and 0.01 (per 1,000); the published script sums float32 values after a sort
print("largest difference from the table: AUC %.4f (table rounds to 0.1), per 1,000 cells %.4f (rounds to 0.01)"
      % (dA, dP))
assert dA <= 0.06 and dP <= 0.006
assert set(ref.index[ref.passes_after_per_1000_cells & ref.set.isin(["induced", "both directions"])]) == set(kept142)
print("matches supp_auc_direction_genes.csv: all 267 genes, all 6 AUCs and 6 per-1,000 AUCs, and the 142")

out = pd.DataFrame(index=genes)
out["protein_coding"] = is_pc
for c in ORDER:
    out["AUC " + NAME[c]] = A[c].round(3)
    out["AUC per 1,000 cells " + NAME[c]] = PERK[c].round(4)
for c in NM:
    out["log2FC as filtered " + NAME[c]] = L[c].round(4)
    out["log2FC per 1,000 cells " + NAME[c]] = LN[c].round(4)
out["AUC floor met"] = floor
out["AUC hit"] = out.index.isin(hits)
out["in the 228"] = out.index.isin(induced228)
out["in the 142"] = out.index.isin(kept142)
out.to_csv(os.path.join(HERE, "auc_all_genes.csv"))
print("wrote pseudobulk_counts.csv (%d genes x 12 samples), pseudobulk_samples.csv, auc_all_genes.csv" % len(genes))
