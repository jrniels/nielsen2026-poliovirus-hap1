#!/usr/bin/env python3
"""Adopted 2026-10-13: the >= 500-genes floor, dataset-wide. On expt3.h5ad's 17,517 post-QC cells, keep those with
>= 500 genes detected (17,476). Writes (1) expt3_cells_floor500.csv — one row per expt3.h5ad cell with keep True/False, in
expt3.h5ad's order, for any script that reads expt3.h5ad; (2) the AUC gene rule on the kept cells, one row per gene in
any set, as../r254_r262_auc_rule_20261012/auc_rule_genes.csv."""
import numpy as np, pandas as pd
exec(open("../r254_r262_auc_rule_20261012/auc_rule.py").read().split("ALL = rule(")[0])
Q = pd.read_csv("cells_qc.csv.gz")
key = (a.obs["sample_id"].astype(str) + "|" + a.obs_names).values
keep = Q.set_index(Q.sample_id + "|" + Q.barcode).loc[key, "f_g500"].values
ng = a.obs["n_genes_by_counts"].values
print("expt3.h5ad n_genes_by_counts >= 500 agrees with the h5-derived floor: %s" % bool(((ng >= 500) == keep).all()))
M = pd.DataFrame({"obs_name": a.obs_names, "sample_id": a.obs["sample_id"].astype(str).values,
                  "condition": cond, "n_genes_by_counts": ng, "keep_floor500": keep})
M.to_csv("expt3_cells_floor500.csv", index=False)
print("cells kept %d of %d; by condition:" % (keep.sum(), len(keep)), M.groupby("condition").keep_floor500.agg(lambda x: "%d/%d" % (x.sum(), len(x))).to_dict())
R = rule(keep); OLD = rule(np.ones(a.n_obs, bool))
print("gene rule on the kept cells: induced %d (up only %d + both %d), reduced %d; both: %s" % (len(R["up"]), len(R["up_only"]), len(R["both"]), len(R["down"]), ",".join(sorted(R["both"]))))
print("vs the 143 / 43: induced +%s -%s; reduced +%s -%s" % (sorted(R["up"] - OLD["up"]) or 0, sorted(OLD["up"] - R["up"]) or 0, sorted(R["down"] - OLD["down"]) or 0, sorted(OLD["down"] - R["down"]) or 0))
rows = []
for g in sorted(R["up"] | R["down"]):
    rows.append({"gene": g, "direction": "both" if g in R["both"] else "up" if g in R["up"] else "down",
                 **{"log2FC_per1000_" + c: R["LN"].loc[g, c] for c in NM}, "raw_AUC_max": R["A"].loc[g].max()})
pd.DataFrame(rows).to_csv("auc_rule_genes_floor500.csv", index=False)
print("wrote expt3_cells_floor500.csv, auc_rule_genes_floor500.csv (%d genes)" % len(rows))
