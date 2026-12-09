#!/usr/bin/env python3
""" phase 1: per-cell expression tables, scRNA-seq expt 3.
Genes as rows (the 142:../qc_floor_option3_20261012/auc_rule_genes_floor500.csv, direction up or both), one column per cell, one sheet
per condition. Cells: the 17,476 analysed (expt3.h5ad cells passing the >= 500-genes floor; mask
../qc_floor_option3_20261012/expt3_cells_floor500.csv). Two workbooks:
  expt3_142genes_per_cell_raw_counts.xlsx layers["counts"] raw UMI counts
  expt3_142genes_per_cell_normalized.xlsx layers["lognorm"] normalize_total(1e4) + log1p, the values the AUC uses
Columns are "<sample_id> <barcode>". Checks: column counts against Table S1 sheet C; AUC per 1,000 cells recomputed from the normalized
workbook's own values against Table S1 (six-condition version).
  python3 rg12_phase1.py | tee rg12_phase1.out.txt
"""
import numpy as np, pandas as pd, anndata as ad
from scipy.integrate import trapezoid
MS = "./"
S1 = "data/inputs/AUC values table/Table S1 - Fig 2 values (plus, jrn142 six conditions) 20261021_r2.xlsx"
SHEETS = [("mock", "mock"), ("30 min", "30/0"), ("60 min", "60/0"), ("90 min", "60/30 guhcl"), ("60+30 min", "60/30 medium"), ("60+60 min", "60/60 medium")]
S1NAME = {"mock": "Mock", "30 min": "30 min", "60 min": "60 min", "90 min": "90 min", "60+30 min": "60 + 30 min", "60+60 min": "60 + 60 min"}
a = ad.read_h5ad(MS + "expt3.h5ad")
F = pd.read_csv("../qc_floor_option3_20261012/expt3_cells_floor500.csv"); assert (F.obs_name.values == a.obs_names.values).all()
G = pd.read_csv("../qc_floor_option3_20261012/auc_rule_genes_floor500.csv")
genes = sorted(G.gene[G.direction.isin(["up", "both"])]); assert len(genes) == 142
gi = [list(a.var_names).index(g) for g in genes]
keep = F.keep_floor500.values; cond = a.obs["condition"].astype(str).values; sid = a.obs["sample_id"].astype(str).values
def dense(layer, mask):
    X = a.layers[layer][mask][:, gi]; return np.asarray(X.toarray() if hasattr(X, "toarray") else X)
s1c = pd.read_excel(S1, "C")
print("genes 142 (alphabetical); cells", keep.sum())
README = pd.DataFrame({"item": ["what", "genes", "cells", "columns", "source", "built"],
    "value": ["Per-cell expression, scRNA-seq expt 3; genes as rows, one column per cell, one sheet per condition",
              "the 142 genes selected by the AUC rule on the >= 500-genes floor (141 induced + TTLL9, both directions)",
              "the 17,476 analysed cells (passing QC and >= 500 genes detected); mock 2,932 · 30 min 2,727 · 60 min 2,909 · 90 min 2,790 · 60+30 min 2,633 · 60+60 min 3,485",
              "<sample_id> <barcode>; sample ids give condition and replicate (A/B)",
              "expt3.h5ad (layers 'counts' and 'lognorm'); the earlier run, rg12_phase1.py", "2026-10-23"]})
for layer, out, fmt in (("counts", "expt3_142genes_per_cell_raw_counts.xlsx", None), ("lognorm", "expt3_142genes_per_cell_normalized.xlsx", 6)):
    with pd.ExcelWriter(out, engine="xlsxwriter") as W:
        r = README.copy(); r.loc[len(r)] = ["values", "raw UMI counts (integers)" if layer == "counts" else "log1p of counts normalised to 10,000 per cell: the values the AUC is computed on"]
        r.to_excel(W, "README", index=False)
        for sheet, c in SHEETS:
            m = keep & (cond == c); X = dense(layer, m)
            cols = [f"{s} {b}" for s, b in zip(sid[m], a.obs_names[m])]
            df = pd.DataFrame(X.T, index=genes, columns=cols)
            df = df.astype(int) if layer == "counts" else df.astype(float).round(fmt)
            df.index.name = "gene"; df.to_excel(W, sheet)
            n_s1 = int(s1c.loc[s1c.condition == S1NAME[sheet], "cells"].iloc[0])
            msg = "%-10s %s: %d cells (Table S1 %d) %s" % (sheet, layer, m.sum(), n_s1, "OK" if m.sum() == n_s1 else "MISMATCH")
            if layer == "lognorm":
                auc = trapezoid(np.sort(X, axis=0), np.arange(X.shape[0]), axis=0) / X.shape[0] * 1000
                ref = s1c[s1c.condition == S1NAME[sheet]].set_index("gene")["AUC per 1,000 cells"]
                sh = [g for g in ref.index if g in genes]
                d = np.abs(pd.Series(auc, index=genes).loc[sh] - ref.loc[sh])
                msg += " | AUC per 1,000 recomputed vs Table S1, %d genes: max |diff| %.2e" % (len(sh), d.max())
            print(msg)
    print("wrote", out)
