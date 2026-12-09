#!/usr/bin/env python3
""" step 1: per-cell depth of every group that a placed per-cell scRNA panel compares.
Expt 3: expt3.h5ad 'counts', the 17,476 cells above the 500-gene floor, all 12 samples (six conditions x 2).
Expt 1: the Cell Ranger h5s, total UMIs < 70,000 and mtRNA < 10% ( /): mock_hyd_a, mock_hyd_c, PV-UnaG_hiMOI_Hyd_A-C.
Two depth measures per cell: host UMIs (the 18,902 protein-coding genes, as) and total molecules (every feature incl. PV_genome,
the denominator of log1p CP10k and so of the AUC). Ratio = condition median / its own mock's median; <= 1.25 counts as equal enough.
  ~/Library/jupyterlab-desktop/jlab_server/bin/python3 -I -W ignore 01_depths.py | tee 01_depths.out.txt
"""
import numpy as np, pandas as pd, anndata as ad, scanpy as sc, scipy.sparse as sp

MS = "./"
SC = "./analysis/analysis-scrna-seq/"
E1 = "~/Desktop/cameron lab/scRNA-seq/seurat markdown & analysis/h5 files to share/expt1 h5 files/"
genes_pc = pd.read_csv(SC + "expt1_per_cell_tables_20261025/expt1_full_raw_counts_mock_hydantoin.csv.gz", usecols=[0]).iloc[:, 0]
genes_pc = [g for g in genes_pc if g != "PV_genome"]; assert len(genes_pc) == 18902

COND3 = {"mock": "Mock", "30_0": "30", "60_0": "60", "60_30_GuHCl": "60+30 GuHCl (90)", "60_30_medium": "60+30",
         "60_60_medium": "60+60"}
a = ad.read_h5ad(MS + "expt3.h5ad")
keep = pd.read_csv(SC + "qc_floor_option3_20261012/expt3_cells_floor500.csv")
assert (keep.obs_name.values == a.obs_names.values).all()
k = keep.keep_floor500.values; assert k.sum() == 17476
X = a.layers["counts"][k]; X = sp.csr_matrix(X)
vi = pd.Index(a.var_names)
sid = a.obs["sample_id"].astype(str).values[k]
e3 = pd.DataFrame({"experiment": "expt 3", "sample": sid, "barcode": a.obs_names[k].values,
                   "host_umis": np.asarray(X[:, vi.get_indexer(genes_pc)].sum(1)).ravel(),
                   "total_molecules": np.asarray(X.sum(1)).ravel(),
                   "pv_umis": np.asarray(X[:, vi.get_loc("PV_genome")].todense()).ravel()})
e3["condition"] = e3["sample"].str.rsplit("_", n=1).str[0].map(COND3); assert e3.condition.notna().all()
e3["mock_of"] = "Mock"

CELLS = {"mock_hyd_a": 993, "mock_hyd_c": 1451, "PV-UnaG_hiMOI_Hyd_A": 998, "PV-UnaG_hiMOI_Hyd_B": 1270, "PV-UnaG_hiMOI_Hyd_C": 1140}
fr = []
for s, n in CELLS.items():
    b = sc.read_10x_h5(E1 + s + ".h5"); b.var_names_make_unique()
    M = sp.csr_matrix(b.X).astype(np.int64); v = pd.Index(b.var_names)
    tot = np.asarray(M.sum(1)).ravel(); mt = np.asarray(M[:, v.str.startswith("MT-")].sum(1)).ravel() / tot * 100
    kk = (tot < 70000) & (mt < 10); assert kk.sum() == n, (s, kk.sum())
    M = M[kk]
    fr.append(pd.DataFrame({"experiment": "expt 1", "sample": s, "barcode": b.obs_names[kk].values,
                            "host_umis": np.asarray(M[:, v.get_indexer(genes_pc)].sum(1)).ravel(), "total_molecules": tot[kk],
                            "pv_umis": np.asarray(M[:, v.get_loc("PV_genome")].todense()).ravel(),
                            "condition": "6 h mock" if s.startswith("mock") else "6 h", "mock_of": "6 h mock"}))
D = pd.concat([e3] + fr, ignore_index=True)
D.to_csv("rg70_per_cell_depth.csv.gz", index=False)

ORDER = list(COND3.values()) + ["6 h mock", "6 h"]
g = D.groupby("condition").agg(experiment=("experiment", "first"), cells=("barcode", "size"),
                               median_host_umis=("host_umis", "median"), median_total_molecules=("total_molecules", "median"),
                               p5_total_molecules=("total_molecules", lambda x: np.percentile(x, 5)),
                               mock_of=("mock_of", "first")).reindex(ORDER)
g["ratio_host_vs_own_mock"] = [g.loc[c, "median_host_umis"] / g.loc[g.loc[c, "mock_of"], "median_host_umis"] for c in g.index]
g["ratio_total_vs_own_mock"] = [g.loc[c, "median_total_molecules"] / g.loc[g.loc[c, "mock_of"], "median_total_molecules"] for c in g.index]
dev = np.maximum(g.ratio_total_vs_own_mock, 1 / g.ratio_total_vs_own_mock)
g["equal_enough_le_1.25"] = np.where(dev <= 1.25, "yes", "no")
print("per-cell depth by condition (medians; ratio = condition / its own mock):")
print(g.round(3).to_string())
s = D.groupby(["condition", "sample"]).host_umis.median().reindex(ORDER, level=0)
print("\nmedian host UMIs by sample:\n" + s.round(0).to_string())
print("\nexpt 3 early collections used by RG61/RG65 (Mock, 60, 60+30, 60+60): host-UMI medians %s" %
      g.loc[["Mock", "60", "60+30", "60+60"], "median_host_umis"].to_dict())
print("expt 3 6 h mock vs expt 3 mock (not compared in any panel, shown side by side in Fig 6A): host ratio %.2f" %
      (g.loc["6 h mock", "median_host_umis"] / g.loc["Mock", "median_host_umis"]))
g.round(4).to_csv("rg70_depth_by_condition.csv")
print("wrote rg70_depth_by_condition.csv, rg70_per_cell_depth.csv.gz")
