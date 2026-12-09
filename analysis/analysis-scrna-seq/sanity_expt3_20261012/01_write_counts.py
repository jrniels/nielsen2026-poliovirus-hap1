#!/usr/bin/env python3
"""Sanity rerun, step 1: one gene x cell count table per expt 3 sample, as collaborator's save_counts writes it, with author's 2026-08-05 fix:
index_label="GeneID", without which Sanity silently drops each sample's first cell (figure_notes.md).
Tab-separated: the v1.1.2 macOS binary reads 0 cells from a comma-separated file (tested 2026-10-12); collaborator ran
the Linux binary on CSV. The separator changes no value.

Input: the Cell Ranger multi per-sample filtered matrices author's 08-05 reconstruction used
(scRNA-seq/txg-macos-v1.3.1/per_sample_outs/<SAMPLE>/count/sample_filtered_feature_bc_matrix.h5). No cell QC, as collaborator's.
Sample names are written in collaborator's scheme (30_0_a... mock_b), which the Rmd's treatment parsing expects.
"""
import os, hashlib
import scanpy as sc, pandas as pd, numpy as np

SRC = "~/Desktop/cameron lab/scRNA-seq/txg-macos-v1.3.1/per_sample_outs/"
SAMPLES = ["30_0_A", "30_0_B", "60_0_A", "60_0_B", "60_30_GuHCl_A", "60_30_GuHCl_B", "60_30_medium_A",
           "60_30_medium_B", "60_60_medium_A", "60_60_medium_B", "mock_A", "mock_B"]
rows = []
for s in SAMPLES:
    brent = s.replace("GuHCl", "guhcl")[:-1] + s[-1].lower()
    p = SRC + s + "/count/sample_filtered_feature_bc_matrix.h5"
    m = sc.read_10x_h5(p)
    df = pd.DataFrame(m.X.todense().astype(np.int64), columns=m.var_names)
    out = "counts/%s.txt" % brent
    df.T.to_csv(out, sep="\t", index=True, index_label="GeneID")
    pv = int(df["PV_genome"].sum()) if "PV_genome" in df.columns else None
    rows.append({"sample": brent, "source": p.replace(SRC, ""), "cells": m.n_obs, "features": m.n_vars,
                 "total_UMI": int(df.values.sum()), "PV_genome_UMI": pv,
                 "sha256_h5": hashlib.sha256(open(p, "rb").read()).hexdigest()[:16]})
    print(rows[-1])
pd.DataFrame(rows).to_csv("01_counts_manifest.csv", index=False)
