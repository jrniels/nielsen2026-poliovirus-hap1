#!/usr/bin/env python3
""" phase 2 (on hand, in case collaborator asks): all 36,602 features of expt3.h5ad (36,601 genes + PV_genome), genes as rows, one column per
analysed cell, one gzip-compressed CSV per condition and layer (raw counts; normalized lognorm). Same 17,476 cells and column labels as phase 1.
  python3 rg12_phase2.py | tee rg12_phase2.out.txt (decompress: gunzip -k <file>.csv.gz)
"""
import gzip, numpy as np, pandas as pd, anndata as ad
MS = "./"
SHEETS = [("mock", "mock"), ("30min", "30/0"), ("60min", "60/0"), ("90min", "60/30 guhcl"), ("60+30min", "60/30 medium"), ("60+60min", "60/60 medium")]
a = ad.read_h5ad(MS + "expt3.h5ad")
F = pd.read_csv("../qc_floor_option3_20261012/expt3_cells_floor500.csv"); assert (F.obs_name.values == a.obs_names.values).all()
keep = F.keep_floor500.values; cond = a.obs["condition"].astype(str).values; sid = a.obs["sample_id"].astype(str).values
genes = a.var_names.to_numpy(); print("features", len(genes))
for layer, tag, fmt in (("counts", "raw_counts", "%d"), ("lognorm", "normalized", "%.6g")):
    for name, c in SHEETS:
        m = keep & (cond == c); X = a.layers[layer][m]; X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
        cols = ["gene"] + [f"{s} {b}" for s, b in zip(sid[m], a.obs_names[m])]
        out = f"expt3_all_genes_{tag}_{name}.csv.gz"
        with gzip.open(out, "wt", compresslevel=6) as fh:
            fh.write(",".join(cols) + "\n")
            XT = X.T
            for i, g in enumerate(genes):
                fh.write(g + "," + ",".join(fmt % v if v != 0 else "0" for v in XT[i]) + "\n")
        print("%-28s %d genes x %d cells" % (out, len(genes), m.sum()), flush=True)
