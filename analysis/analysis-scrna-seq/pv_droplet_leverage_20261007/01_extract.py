#!/usr/bin/env python3
"""
, step 1: per-cell inputs for a leverage check on Fig 3's viral RNA/cell slope.

Written 2026-10-07 (Chicago) by Claude.

THE QUESTION (open-items). C35 clears the PV-dominated droplets on the ground that they are ~0.1% of cells.
But they carry the highest per-cell viral RNA, so they sit at the end of the regressor in
`expression ~ PV_genome + (1 | sample)` (infected cells only). Do they move the slopes?

WHAT THIS CAN AND CANNOT DO. The published fits use Sanity values.
This uses the same cells' log-normalized values from expt3.h5ad, for the genes and for PV_genome, in the same
model. It is a proxy: it shows whether these droplets have leverage on this design. It does not reproduce the
published coefficients.

BOTH DROPLET DEFINITIONS (unreconciled):
  share rule PV_genome >= 10% of the cell's UMIs (supp 04 panel C)
  count rule PV_genome > 100 UMIs (fig1_high_pv_tail_cells.csv, C35)

OUTPUT: cells_infected_142.csv.gz (infected cells x [sample, PV lognorm, PV counts, share, flags, 142 genes]),
        droplets.csv
  python3 01_extract.py | tee 01_extract.out.txt
"""
import os

import anndata as ad
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
H5 = "./expt3.h5ad"
AUC = os.path.join(os.path.dirname(HERE), "scrna_pseudobulk_20260928", "auc_all_genes.csv")

a = ad.read_h5ad(H5, backed="r")
genes = list(pd.read_csv(AUC, index_col=0).query("`in the 142`").index)
assert len(genes) == 142
obs = a.obs[["condition", "sample_id", "total_counts"]].copy()
obs["condition"] = obs.condition.astype(str)
idx = {g: i for i, g in enumerate(a.var_names)}
C = a.layers["counts"]
Lg = a.layers["lognorm"]
pv_i = idx["PV_genome"]
obs["PV_counts"] = np.asarray(C[:, pv_i].todense()).ravel()
obs["PV_lognorm"] = np.asarray(Lg[:, pv_i].todense()).ravel()
obs["PV_share"] = obs.PV_counts / obs.total_counts
obs["share_rule"] = obs.PV_share >= 0.10
obs["count_rule"] = obs.PV_counts > 100

for rule in ("share_rule", "count_rule"):
    f = obs[obs[rule]]
    print("%-10s %2d droplets; in mock: %d; conditions: %s" % (rule, len(f), (f.condition == "mock").sum(),
          f.condition.value_counts().to_dict()))
both = obs.share_rule & obs.count_rule
print("in both: %d; share only: %d; count only: %d" % (both.sum(), (obs.share_rule & ~obs.count_rule).sum(),
                                                         (~obs.share_rule & obs.count_rule).sum()))

inf = obs[obs.condition != "mock"].copy()
pct = (inf.PV_lognorm.rank(pct=True))
print("infected cells %d; PV lognorm: median %.2f, 99th pct %.2f, max %.2f"
      % (len(inf), inf.PV_lognorm.median(), inf.PV_lognorm.quantile(0.99), inf.PV_lognorm.max()))
for rule in ("share_rule", "count_rule"):
    print("  %s droplets: PV lognorm %.2f-%.2f, percentile of the regressor %.4f-%.4f"
          % (rule, inf.loc[inf[rule], "PV_lognorm"].min(), inf.loc[inf[rule], "PV_lognorm"].max(),
             pct[inf[rule]].min(), pct[inf[rule]].max()))

cols = [idx[g] for g in genes]
E = pd.DataFrame(np.asarray(Lg[np.where(obs.condition.values != "mock")[0]][:, cols].todense()),
                 index=inf.index, columns=genes)
out = pd.concat([inf[["sample_id", "PV_lognorm", "PV_counts", "PV_share", "share_rule", "count_rule"]], E], axis=1)
out.to_csv(os.path.join(HERE, "cells_infected_142.csv.gz"))
obs[obs.share_rule | obs.count_rule][["condition", "sample_id", "total_counts", "PV_counts", "PV_share",
                                      "share_rule", "count_rule"]].to_csv(os.path.join(HERE, "droplets.csv"))
print("wrote cells_infected_142.csv.gz (%d cells x %d genes), droplets.csv" % (len(out), len(genes)))
