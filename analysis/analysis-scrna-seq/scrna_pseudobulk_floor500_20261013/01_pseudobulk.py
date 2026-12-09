#!/usr/bin/env python3
"""Pseudobulk check ('s "all 142 significant") redone on the adopted cells and list (2026-10-13): raw UMI counts
summed per sample over expt3.h5ad cells passing the >= 500-genes floor (17,476), as../scrna_pseudobulk_20260928/01 does
on all 17,517. Writes pseudobulk_counts.csv, pseudobulk_samples.csv for 02_edger.R (copied unchanged)."""
import numpy as np, pandas as pd, anndata as ad
H5 = "./expt3.h5ad"
ORDER = ["mock", "30/0", "60/0", "60/30 guhcl", "60/30 medium", "60/60 medium"]
a = ad.read_h5ad(H5, backed="r"); obs = a.obs[["condition", "sample_id"]].astype(str)
M = pd.read_csv("../qc_floor_option3_20261012/expt3_cells_floor500.csv")
assert (M.obs_name.values == a.obs_names.values).all(); keep = M.keep_floor500.values; assert keep.sum() == 17476
C = a.layers["counts"].tocsr(); genes = a.var_names.to_numpy()
samples = sorted(obs.sample_id.unique(), key=lambda s: (ORDER.index(obs.loc[obs.sample_id == s, "condition"].iloc[0]), s))
PB = pd.DataFrame({s: np.asarray(C[((obs.sample_id == s).values) & keep].sum(axis=0)).ravel() for s in samples}, index=genes)
st = pd.DataFrame({"sample_id": samples, "condition": [obs.loc[obs.sample_id == s, "condition"].iloc[0] for s in samples],
                   "cells": [int(((obs.sample_id == s).values & keep).sum()) for s in samples]})
st["replicate"] = st.sample_id.str[-1]
PB.to_csv("pseudobulk_counts.csv"); st.to_csv("pseudobulk_samples.csv", index=False); print(st.to_string(index=False))
