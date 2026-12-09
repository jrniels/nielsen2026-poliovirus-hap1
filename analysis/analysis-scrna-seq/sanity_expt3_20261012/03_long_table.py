#!/usr/bin/env python3
"""Sanity rerun, step 3: the long table for the genes Fig 3 fits, as collaborator's notebook builds it (cells 8-11):
log transcription quotients per cell, PV_genome's own value as a per-cell column, total_time by sample.
Adds each cell's barcode (h5 order = Sanity column order) so droplets can be matched to expt3.h5ad.
Genes: the 143 (r257_fig3_contrast_p_20261012/r257_p_143.csv). Duplicate gene names: the first occurrence keeps the
plain name, as make_unique does. Then gzips each sample's Sanity output.
  python3 03_long_table.py | tee 03_long_table.out.txt
"""
import os, gzip, shutil, glob
import numpy as np, pandas as pd, scanpy as sc

SRC = "~/Desktop/cameron lab/scRNA-seq/txg-macos-v1.3.1/per_sample_outs/"
G143 = pd.read_csv("../r257_fig3_contrast_p_20261012/r257_p_143.csv").gene.tolist(); assert len(G143) == 143
TT = {"30_0": 30, "60_0": 60, "60_30_guhcl": 90, "60_30_medium": 90, "60_60_medium": 120, "mock": 120}
parts, pv_rows = [], []
for d in sorted(glob.glob("sanity_out/*/")):
    s = os.path.basename(d.rstrip("/"))
    f = d + "log_transcription_quotients.txt"
    if not os.path.exists(f):
        f += ".gz"
    L = pd.read_csv(f, sep="\t", index_col=0)
    L = L[~L.index.duplicated(keep="first")]
    h5 = SRC + s[:-1] + s[-1].upper() + "/count/sample_filtered_feature_bc_matrix.h5"
    h5 = h5.replace("guhcl", "GuHCl")
    bc = sc.read_10x_h5(h5).obs_names.to_numpy()
    assert L.shape[1] == len(bc), (s, L.shape, len(bc))
    assert [str(c) for c in L.columns] == [str(i) for i in range(len(bc))]
    miss = [g for g in G143 + ["PV_genome"] if g not in L.index]; assert not miss, (s, miss)
    pv = L.loc["PV_genome"].to_numpy()
    sub = L.loc[G143].T
    sub.index = range(len(bc))
    long = sub.reset_index().rename(columns={"index": "cell"}).melt(id_vars="cell", var_name="gene", value_name="expression")
    long["barcode"] = bc[long.cell.to_numpy()]
    long["PV_genome"] = pv[long.cell.to_numpy()]
    long["sample"] = s
    trt = s.rsplit("_", 1)[0]
    long["treatment"], long["total_time"] = trt, TT[trt]
    long["change_media"] = trt in ("60_30_medium", "60_60_medium")
    parts.append(long)
    pv_rows.append({"sample": s, "cells": len(bc), "PV_mean": pv.mean()})
    print("%-15s cells %5d | genes in Sanity output %d | PV_genome mean %.4f" % (s, len(bc), L.shape[0], pv.mean()))
LT = pd.concat(parts, ignore_index=True)
P = pd.DataFrame(pv_rows)
cells = P.set_index("sample").cells
mock = P["sample"].str.startswith("mock")
mock_mean = (P.PV_mean * P.cells)[mock].sum() / P.cells[mock].sum()
samp_mean = (P.PV_mean * P.cells)[~mock].sum() / P.cells[~mock].sum()
print("PV scale (Rmd l. 831-843, cell means): samp_mean_PV %.4f - mock_mean_PV %.4f = %.4f (08-05 reconstruction: 3.1873)"
      % (samp_mean, mock_mean, samp_mean - mock_mean))
LT.to_csv("sanity_long_143.csv.gz", index=False)
pd.DataFrame({"samp_mean_PV": [samp_mean], "mock_mean_PV": [mock_mean]}).to_csv("pv_scale.csv", index=False)
print("rows %d (%d cells x 143 genes); wrote sanity_long_143.csv.gz, pv_scale.csv" % (len(LT), cells.sum()))
for d in sorted(glob.glob("sanity_out/*/")):
    for n in ("log_transcription_quotients.txt", "ltq_error_bars.txt"):
        p = d + n
        if os.path.exists(p):
            with open(p, "rb") as a, gzip.open(p + ".gz", "wb") as b:
                shutil.copyfileobj(a, b)
            os.remove(p)
print("gzipped Sanity outputs")
