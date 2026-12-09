#!/usr/bin/env python3
""" slim tables. As rg12_phase2_pcg.py, but rows are
only the protein-coding genes averaging >= 1 UMI per cell over all 17,476 analysed cells (exact mean, one list for every condition), in
descending order of that mean, plus PV_genome last. Plain CSV (no unzipping). Same cells, column labels and values as the full files.
Outputs: expt3_slim_{raw_counts,normalized}_<condition>.csv, slim_gene_list.csv, README_for_slim_tables.txt."""
import numpy as np, pandas as pd, anndata as ad
MS = "./"
PCREF = "~/Desktop/cameron lab/fos 2025/paper figures/drafts/every cell x every protein coding gene.csv"
SHEETS = [("mock", "mock"), ("30min", "30/0"), ("60min", "60/0"), ("90min", "60/30 guhcl"), ("60+30min", "60/30 medium"), ("60+60min", "60/60 medium")]
a = ad.read_h5ad(MS + "expt3.h5ad")
F = pd.read_csv("../qc_floor_option3_20261012/expt3_cells_floor500.csv"); assert (F.obs_name.values == a.obs_names.values).all()
keep = F.keep_floor500.values; cond = a.obs["condition"].astype(str).values; sid = a.obs["sample_id"].astype(str).values
pc = set(pd.read_csv(PCREF, nrows=0, low_memory=False).columns.str.strip()); V = a.var_names.to_numpy()
pci = np.array([i for i, g in enumerate(V) if g in pc]); assert len(pci) == 18902
mean = np.asarray(a.layers["counts"][keep][:, pci].mean(0)).ravel(); sel = pci[mean >= 1][np.argsort(-mean[mean >= 1])]
gi = list(sel) + [list(V).index("PV_genome")]; genes = V[gi]
pd.DataFrame({"gene": V[sel], "mean_umi_per_cell": np.sort(mean[mean >= 1])[::-1].round(3)}).to_csv("slim_gene_list.csv", index=False)
print("rows: %d protein-coding genes (mean >= 1 UMI per cell) + PV_genome" % len(sel))
for layer, tag, fmt in (("counts", "raw_counts", "%d"), ("lognorm", "normalized", "%.6g")):
    for name, c in SHEETS:
        m = keep & (cond == c); X = a.layers[layer][m][:, gi]; X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
        out = f"expt3_slim_{tag}_{name}.csv"
        with open(out, "w") as fh:
            fh.write(",".join(["gene"] + [f"{s} {b}" for s, b in zip(sid[m], a.obs_names[m])]) + "\n")
            for i, g in enumerate(genes): fh.write(g + "," + ",".join(fmt % v if v != 0 else "0" for v in X[:, i]) + "\n")
        print("%-34s %d rows x %d cells" % (out, len(genes), m.sum()), flush=True)
open("README_for_slim_tables.txt", "w").write("""Slim per-cell tables, scRNA-seq experiment 3 (HAP1), 17,476 cells after QC.

Rows: the %d protein-coding genes that average at least 1 molecule per cell across all cells (the same genes in every file, most to
least expressed), then PV_genome (viral RNA) as the last row. The other ~16,000 protein-coding genes are mostly zeros and are in the
full protein-coding files (expt3_protein_coding_*.csv.gz).
Columns: one per cell, labelled "<sample> <cell barcode>". One file per condition: mock, 30 min, 60 min, 90 min (60 min + 30 min
GuHCl), 60+30 min, 60+60 min.
raw_counts: molecules (UMIs) counted per gene per cell.
normalized: each cell's counts divided by that cell's total molecules, multiplied by 10,000, then log(1 + x) (natural log); the
standard Seurat/scanpy normalization. Not Sanity values.
Gene list with each gene's average molecules per cell: slim_gene_list.csv.
""" % len(sel))
