#!/usr/bin/env python3
""": every protein-coding gene in one small workbook.
One row per gene (the 18,902 of../rg12_per_cell_tables_20261023/rg12_phase2_pcg.py, plus PV_genome); for each condition the cells,
cells detected (>= 1 UMI), % detected, mean and maximum UMIs per cell, and the mean normalized value (log1p CP10k, as the per-cell files).
Same 17,476 cells as the per-cell files. Checks: cells per condition against Table S1 sheet C; detected / mean / max for four genes
recomputed from the shipped expt3_protein_coding_raw_counts_<condition>.csv.gz files (every condition).
  python 01_gene_summary.py | tee 01_gene_summary.out.txt
"""
import gzip, numpy as np, pandas as pd, anndata as ad

MS = "./"
RG12 = "../rg12_per_cell_tables_20261023/"
PCREF = "~/Desktop/cameron lab/fos 2025/paper figures/drafts/every cell x every protein coding gene.csv"
S1 = MS + "figure work/AUC values table/Table S1 - Fig 2 values (plus, jrn142 six conditions) 20261021_r2.xlsx"
SHEETS = [("mock", "mock", "Mock"), ("30 min", "30/0", "30 min"), ("60 min", "60/0", "60 min"), ("90 min", "60/30 guhcl", "90 min"),
          ("60+30 min", "60/30 medium", "60 + 30 min"), ("60+60 min", "60/60 medium", "60 + 60 min")]
a = ad.read_h5ad(MS + "expt3.h5ad")
F = pd.read_csv("../qc_floor_option3_20261012/expt3_cells_floor500.csv"); assert (F.obs_name.values == a.obs_names.values).all()
keep = F.keep_floor500.values; cond = a.obs["condition"].astype(str).values
pc = set(pd.read_csv(PCREF, nrows=0, low_memory=False).columns.str.strip())
V = a.var_names.to_numpy(); gi = [i for i, g in enumerate(V) if g in pc]; assert len(gi) == 18902
gi.append(list(V).index("PV_genome")); genes = V[gi]
slim = pd.read_csv(RG12 + "slim_gene_list.csv").gene.tolist()
s1c = pd.read_excel(S1, "C")

out = pd.DataFrame({"gene": genes})
out["in slim files"] = ["yes" if g in set(slim) or g == "PV_genome" else "" for g in genes]
stats = {}
for name, c, s1name in SHEETS:
    m = keep & (cond == c)
    n_s1 = int(s1c.loc[s1c.condition == s1name, "cells"].iloc[0]); assert m.sum() == n_s1, (name, m.sum(), n_s1)
    X = a.layers["counts"][m][:, gi].astype(np.float64); L = a.layers["lognorm"][m][:, gi].astype(np.float64)  # float32 sums drift
    det = np.asarray((X > 0).sum(0)).ravel()
    mean = np.asarray(X.mean(0)).ravel(); mx = np.asarray(X.max(0).toarray() if hasattr(X, "toarray") else X.max(0)).ravel()
    out[f"{name}: cells detected"] = det
    out[f"{name}: % detected"] = (100 * det / m.sum()).round(2)
    out[f"{name}: mean UMIs per cell"] = mean.round(4)
    out[f"{name}: max UMIs"] = mx.astype(int)
    out[f"{name}: mean normalized"] = np.asarray(L.mean(0)).ravel().round(4)
    stats[name] = (m.sum(), dict(zip(genes, zip(det, mean, mx))))
    print(f"{name:10s} {m.sum():5d} cells (Table S1 {n_s1}); genes detected in >= 1 cell: {(det[:-1] > 0).sum():,} of 18,902")

# independent check against the shipped per-cell files
fname = {"mock": "mock", "30 min": "30min", "60 min": "60min", "90 min": "90min", "60+30 min": "60+30min", "60+60 min": "60+60min"}
CHK = {"FOS", "IQGAP1", "IFNL1", "PV_genome"}
for name, *_ in SHEETS:
    found = {}
    with gzip.open(RG12 + f"expt3_protein_coding_raw_counts_{fname[name]}.csv.gz", "rt") as fh:
        ncell = len(fh.readline().split(",")) - 1
        for line in fh:
            g, rest = line.split(",", 1)
            if g in CHK:
                v = np.array(rest.split(","), dtype=float); found[g] = ((v > 0).sum(), v.mean(), v.max())
                if len(found) == len(CHK): break
    assert ncell == stats[name][0]
    for g, (d, mu, mx) in found.items():
        e = stats[name][1][g]
        assert d == e[0] and np.isclose(mu, e[1]) and mx == e[2], (name, g, (d, mu, mx), e)
print("check: detected, mean and max for", ", ".join(sorted(CHK)), "match the shipped raw-count files in all 6 conditions")

readme = pd.DataFrame({"": [
    "Every protein-coding gene, scRNA-seq experiment 3 (HAP1), summarised per condition. One row per gene (18,902) plus PV_genome (viral RNA).",
    "Cells: the 17,476 analysed cells, the same cells as the per-cell files: mock 2,932 · 30 min 2,727 · 60 min 2,909 · 90 min 2,790 ·",
    "60+30 min 2,633 · 60+60 min 3,485.",
    "Per condition: cells detected = cells with at least 1 molecule (UMI) of the gene; % detected; mean UMIs per cell (over all cells,",
    "zeros included); max UMIs in any one cell; mean normalized = mean of log(1 + counts per 10,000), the per-cell files' normalized values.",
    "'in slim files' = the gene is one of the 2,659 in the slim per-cell files (average at least 1 molecule per cell).",
    "Use Excel's filter on the header row to find genes or sort by any column.",
    "Per-cell values for any list of genes can be supplied as a workbook like the 142-gene one (one sheet per condition).",
]})
with pd.ExcelWriter("expt3_all_protein_coding_genes_summary.xlsx", engine="xlsxwriter") as W:
    readme.to_excel(W, sheet_name="README", index=False, header=False)
    out.to_excel(W, sheet_name="genes", index=False)
    ws = W.sheets["genes"]; ws.freeze_panes(1, 1); ws.autofilter(0, 0, len(out), out.shape[1] - 1)
    ws.set_column(0, 0, 14); ws.set_column(1, out.shape[1] - 1, 11)
    W.sheets["README"].set_column(0, 0, 140)
b = pd.read_excel("expt3_all_protein_coding_genes_summary.xlsx", sheet_name="genes")
assert b.shape == out.shape and (b.gene.values == out.gene.values).all()
print(f"wrote expt3_all_protein_coding_genes_summary.xlsx: {b.shape[0]:,} rows x {b.shape[1]} columns (read back)")
