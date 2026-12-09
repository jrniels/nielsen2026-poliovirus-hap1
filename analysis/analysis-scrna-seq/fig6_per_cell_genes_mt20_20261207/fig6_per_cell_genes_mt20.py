#!/usr/bin/env python3
"""Fig 6 A at < 20% mtRNA needs per-cell UMIs for each panel gene; the co-author's mt20 per-cell tables carry only the
summary columns. This runs the co-author's per_cell from fig_x_full_depth_20261202_mt20/01_per_cell_and_rho_mt20.py,
unchanged (its text is executed), on the 20% gene pool's v2 panel (64 genes, as 02_pool20_mt20.py), and writes the same table
plus one column of raw UMIs per panel gene. 2026-12-07.
Check: every column wrote (cells, host and PV UMIs, PV share, genes detected, fraction, score) equals
mt20_pool20/per_cell_fig_x_full_depth_v2.csv.gz exactly, so the gene columns are the ones those values were computed from.
Usage: python3 fig6_per_cell_genes_mt20.py SC_ROOT H5AD OUT.csv.gz"""
import sys, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
SC, H5, OUTF = sys.argv[1].rstrip("/") + "/", sys.argv[2], sys.argv[3]
src = open(SC + "fig_x_full_depth_20261202_mt20/01_per_cell_and_rho_mt20.py").read()
a, b = src.index("ORDER = ["), src.index("\ndef pspear")
ns = {"np": np, "pd": pd, "ad": ad, "sp": sp, "SC": SC}
exec(compile(src[a:b], "per_cell", "exec"), ns)              # ORDER, S3, REF, per_cell: the co-author's text, unchanged
v = pd.read_csv(SC + "fig_x_20261201_mt20/mt20/membership_v2_all_auc_pool20.csv", index_col=0)
P = list(v.index[v.member]); assert len(P) == 64
D = ns["per_cell"](H5, None, "_mt20", P)
OUT = ["experiment", "collection", "sample", "replicate", "barcode", "host_umis", "pv_umis", "pv_share_pct",
       "genes_detected_v2", "fraction_v2", "score_v2"]
D[OUT + P].to_csv(OUTF, index=False, float_format="%.6g")
A = pd.read_csv(OUTF); Z = pd.read_csv(SC + "fig_x_full_depth_20261202_mt20/mt20_pool20/per_cell_fig_x_full_depth_v2.csv.gz")
assert A[OUT].equals(Z), "differs from the earlier run's mt20_pool20 per-cell table"
print("check: %d cells; all %d of the earlier run's columns equal mt20_pool20's exactly; wrote %d gene columns" % (len(A), len(OUT), len(P)))
print(A.collection.value_counts().reindex(ns["ORDER"]).to_dict())
