#!/usr/bin/env python3
"""Floor-500 Sanity rerun, step 1: per sample, the count table
of the cells that pass the paper's QC (expt3.h5ad) AND >= 500 genes detected — cut from the full tables of
../sanity_expt3_20261012/counts/. Column labels keep each cell's original
index in the Cell Ranger h5, so barcodes stay traceable."""
import pandas as pd
Q = pd.read_csv("../qc_floor_option3_20261012/cells_qc.csv.gz")
Q["keep"] = Q.paper_qc & Q.f_g500
rows = []
for s, q in Q.groupby("sample_id", sort=False):
    q = q.reset_index(drop=True); b = s.replace("GuHCl", "guhcl")[:-1] + s[-1].lower()
    C = pd.read_csv("../sanity_expt3_20261012/counts/%s.txt" % b, sep="\t", index_col=0)
    assert C.shape[1] == len(q) and list(C.columns) == [str(i) for i in range(len(q))]
    C.loc[:, q.keep.values].to_csv("counts/%s.txt" % b, sep="\t", index_label="GeneID")
    rows.append({"sample": b, "cells_cellranger": len(q), "paper_qc": int(q.paper_qc.sum()), "kept": int(q.keep.sum())})
    print(rows[-1])
M = pd.DataFrame(rows); M.to_csv("01_counts_manifest.csv", index=False)
print("total kept", M.kept.sum()); assert M.kept.sum() == 17476
Q[["sample_id", "barcode", "genes", "total", "paper_qc", "f_g500", "keep"]].to_csv("cells_floor500.csv.gz", index=False)
