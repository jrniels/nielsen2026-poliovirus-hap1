#!/usr/bin/env python3
"""Downstream check for excluding the 19 share-rule cells: does the AUC gene rule move? expt3.h5ad holds 18 of the
19 (one failed QC). Same rule and code as r254_r262_auc_rule_20261012/auc_rule.py."""
import sys, numpy as np, pandas as pd, anndata as ad
sys.argv = ["x"]
exec(open("../r254_r262_auc_rule_20261012/auc_rule.py").read().split("ALL = rule(")[0])   # loads data, defines rule
P = pd.read_csv("droplets_19_profile.csv")
key = set(P.sample_id + "|" + P.barcode)
drop = (a.obs["sample_id"].astype(str) + "|" + a.obs_names).isin(key).values
print("of the 19, in expt3.h5ad: %d" % drop.sum())
ALL, NO19 = rule(np.ones(a.n_obs, bool)), rule(~drop)
for k in ("up", "down", "both"):
    print("  %-5s %d -> %d | joins %s | leaves %s" % (k, len(ALL[k]), len(NO19[k]), sorted(NO19[k] - ALL[k]) or "none", sorted(ALL[k] - NO19[k]) or "none"))
