#!/usr/bin/env python3
""" exact refit, step a: PV-dominated droplets among the cells Sanity was run on (every Cell Ranger cell; collaborator's
pipeline applies no QC). Same two rules as pv_droplet_leverage_20261007/01_extract.py: share rule PV >= 10% of the
cell's UMIs; count rule > 100 PV UMIs. Also marks the 18/30 flagged there (expt3.h5ad, after QC).
  python3 05a_flag_droplets.py | tee 05a_flag_droplets.out.txt
"""
import numpy as np, pandas as pd, scanpy as sc
SRC = "~/Desktop/cameron lab/scRNA-seq/txg-macos-v1.3.1/per_sample_outs/"
old = pd.read_csv("../pv_droplet_leverage_20261007/droplets.csv", index_col=0)
old["key"] = old.sample_id + "|" + old.index
rows = []
for s in ["30_0_A", "30_0_B", "60_0_A", "60_0_B", "60_30_GuHCl_A", "60_30_GuHCl_B", "60_30_medium_A", "60_30_medium_B",
          "60_60_medium_A", "60_60_medium_B", "mock_A", "mock_B"]:
    m = sc.read_10x_h5(SRC + s + "/count/sample_filtered_feature_bc_matrix.h5")
    tot = np.asarray(m.X.sum(axis=1)).ravel(); pv = np.asarray(m[:, "PV_genome"].X.todense()).ravel()
    rows.append(pd.DataFrame({"sample": s.replace("GuHCl", "guhcl")[:-1] + s[-1].lower(), "sample_id": s,
                              "barcode": m.obs_names, "total_counts": tot, "PV_counts": pv, "PV_share": pv / tot}))
D = pd.concat(rows, ignore_index=True)
D["share_rule"], D["count_rule"] = D.PV_share >= 0.10, D.PV_counts > 100
key = D.sample_id + "|" + D.barcode
D["in_r192_share18"] = key.isin(old.key[old.share_rule.astype(bool)])
D["in_r192_count30"] = key.isin(old.key[old.count_rule.astype(bool)])
assert D.in_r192_share18.sum() == 18 and D.in_r192_count30.sum() == 30
inf = ~D["sample"].str.startswith("mock")
print("cells Sanity ran on: %d (infected %d)" % (len(D), inf.sum()))
for r in ("share_rule", "count_rule"):
    print("  %s: %d cells (%d infected, %d mock); of them in the 10-07 set: %d"
          % (r, D[r].sum(), (D[r] & inf).sum(), (D[r] & ~inf).sum(),
             (D[r] & D["in_r192_" + ("share18" if r == "share_rule" else "count30")]).sum()))
D[D.share_rule | D.count_rule | D.in_r192_share18 | D.in_r192_count30].to_csv("droplets_all_cells.csv", index=False)
D[["sample", "barcode", "share_rule", "count_rule", "in_r192_share18", "in_r192_count30"]].to_csv("cell_flags.csv.gz", index=False)
print("wrote droplets_all_cells.csv, cell_flags.csv.gz")
