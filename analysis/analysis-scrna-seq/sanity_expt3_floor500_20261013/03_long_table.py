#!/usr/bin/env python3
"""Floor-500 rerun, step 3: long table for the 142 (the 143 less LAMA3, which the floor removes from the gene rule), as
../sanity_expt3_20261012/03_long_table.py, with barcodes mapped from each column's original h5 index; PV scale on the kept cells."""
import os, gzip, shutil, glob
import numpy as np, pandas as pd
G = [g for g in pd.read_csv("../r257_fig3_contrast_p_20261012/r257_p_143.csv").gene if g != "LAMA3"]; assert len(G) == 142
Q = pd.read_csv("cells_floor500.csv.gz")
TT = {"30_0": 30, "60_0": 60, "60_30_guhcl": 90, "60_30_medium": 90, "60_60_medium": 120, "mock": 120}
parts, pv_rows = [], []
for d in sorted(glob.glob("sanity_out/*/")):
    s = os.path.basename(d.rstrip("/")); sid = s.replace("guhcl", "GuHCl")[:-1] + s[-1].upper()
    f = d + "log_transcription_quotients.txt"; f = f if os.path.exists(f) else f + ".gz"
    L = pd.read_csv(f, sep="\t", index_col=0); L = L[~L.index.duplicated(keep="first")]
    q = Q[Q.sample_id == sid].reset_index(drop=True)
    idx = L.columns.astype(int).to_numpy(); assert q.keep.values[idx].all() and len(idx) == q.keep.sum()
    bc = q.barcode.values[idx]
    pv = L.loc["PV_genome"].to_numpy(); sub = L.loc[G].T; sub.index = range(len(bc))
    long = sub.reset_index().rename(columns={"index": "cell"}).melt(id_vars="cell", var_name="gene", value_name="expression")
    long["barcode"] = bc[long.cell.to_numpy()]; long["PV_genome"] = pv[long.cell.to_numpy()]; long["sample"] = s
    trt = s.rsplit("_", 1)[0]; long["treatment"], long["total_time"] = trt, TT[trt]
    long["change_media"] = trt in ("60_30_medium", "60_60_medium")
    parts.append(long); pv_rows.append({"sample": s, "cells": len(bc), "PV_mean": pv.mean()})
    print("%-15s cells %5d" % (s, len(bc)))
LT = pd.concat(parts, ignore_index=True); P = pd.DataFrame(pv_rows); mock = P["sample"].str.startswith("mock")
sm = (P.PV_mean * P.cells)[~mock].sum() / P.cells[~mock].sum(); mm = (P.PV_mean * P.cells)[mock].sum() / P.cells[mock].sum()
print("cells %d | PV scale %.4f - %.4f = %.4f" % (P.cells.sum(), sm, mm, sm - mm)); assert P.cells.sum() == 17476
LT.to_csv("sanity_long_142.csv.gz", index=False)
pd.DataFrame({"samp_mean_PV": [sm], "mock_mean_PV": [mm]}).to_csv("pv_scale.csv", index=False)
for d in sorted(glob.glob("sanity_out/*/")):
    for n in ("log_transcription_quotients.txt", "ltq_error_bars.txt"):
        p = d + n
        if os.path.exists(p):
            with open(p, "rb") as a, gzip.open(p + ".gz", "wb") as b: shutil.copyfileobj(a, b)
            os.remove(p)
