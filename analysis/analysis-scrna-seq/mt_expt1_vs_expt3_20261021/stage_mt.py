#!/usr/bin/env python3
"""Per-cell %mtRNA, expt 1 and expt 3, one metric.
Metric, as the dissertation's expt1_mt_per_cell.py and expt1_processing_qc_auc.ipynb: Cell Ranger filtered h5,
var_names_make_unique, MT- genes, scanpy calculate_qc_metrics, no cell filtered.
  expt 1: manuscript/scRNA-seq/seurat markdown & analysis/h5 files to share/expt1 h5 files/ (24 samples; the set with correct
          lowMOI/hiMOI labels and genuine hydantoin data — figure-organization-decisions.md; the per-sample-h5-with-virus set
          has swapped PV-UnaG MOI labels and two duplicated hydantoin files). Includes PV-WT MOI 1, which the
          dissertation file leaves out.
  expt 3: scRNA-seq/txg-macos-v1.3.1/per_sample_outs/<S>/count/sample_filtered_feature_bc_matrix.h5 (12 samples, 17,925 cells);
          flags the paper's QC and the >= 500-genes floor (17,476).
  python3 stage_mt.py | tee stage_mt.out.txt -> mt_per_cell_expt1_expt3.csv.gz, mt_summary.csv
"""
import os, numpy as np, pandas as pd, scanpy as sc
E1 = "~/Desktop/cameron lab/scRNA-seq/seurat markdown & analysis/h5 files to share/expt1 h5 files/"
E3 = "~/Desktop/cameron lab/scRNA-seq/txg-macos-v1.3.1/per_sample_outs/"
def qc(path):
    a = sc.read_10x_h5(path); a.var_names_make_unique(); a.var["mt"] = a.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    return a.obs_names.to_numpy(), a.obs.total_counts.values.astype(int), a.obs.n_genes_by_counts.values.astype(int), a.obs.pct_counts_mt.values
rows = []
for f in sorted(os.listdir(E1)):
    if not f.endswith(".h5"): continue
    s = f[:-3]; p = s.split("_")
    if s.startswith("mock"): virus, dose, inh, rep = "mock", "mock", p[1], p[2].upper()
    else: virus, dose, inh, rep = p[0], {"lowMOI": "MOI 0.1", "hiMOI": "MOI 1"}[p[1]], p[2], p[3]
    inh = {"guhcl": "GuHCl", "GuHCl": "GuHCl", "hyd": "hydantoin", "Hyd": "hydantoin"}[inh]
    cond = "mock" if virus == "mock" else "%s %s" % (virus, dose)
    bc, tot, ng, mt = qc(E1 + f)
    rows.append(pd.DataFrame({"experiment": "expt 1 (6 hpi)", "sample": s, "condition": cond, "inhibitor": inh, "replicate": rep,
                              "barcode": bc, "total_counts": tot, "n_genes": ng, "pct_counts_mt": mt}))
for s in ["mock_A", "mock_B", "30_0_A", "30_0_B", "60_0_A", "60_0_B", "60_30_GuHCl_A", "60_30_GuHCl_B",
          "60_30_medium_A", "60_30_medium_B", "60_60_medium_A", "60_60_medium_B"]:
    bc, tot, ng, mt = qc(E3 + s + "/count/sample_filtered_feature_bc_matrix.h5")
    cond = s[:-2].replace("_", "/", 1).replace("_", " ").replace("GuHCl", "guhcl")
    rows.append(pd.DataFrame({"experiment": "expt 3", "sample": s, "condition": cond, "inhibitor": "GuHCl", "replicate": s[-1],
                              "barcode": bc, "total_counts": tot, "n_genes": ng, "pct_counts_mt": mt}))
D = pd.concat(rows, ignore_index=True)
Q = pd.read_csv("../qc_floor_option3_20261012/cells_qc.csv.gz")
k3 = Q.sample_id + "|" + Q.barcode; kD = D["sample"] + "|" + D.barcode
D["expt3_paper_qc"] = kD.map(dict(zip(k3, Q.paper_qc))); D["expt3_floor500"] = kD.map(dict(zip(k3, Q.paper_qc & Q.f_g500)))
assert D[D.experiment == "expt 3"].expt3_paper_qc.notna().all() and D[D.experiment == "expt 3"].expt3_paper_qc.sum() == 17517
# check against the dissertation's file (18 PV-UnaG/mock samples)
old = pd.read_csv("./figures/01 scRNA-seq experiments/expt 1 - 6 hpi GuHCl vs hydantoin/expt1_mt_per_cell.csv")
mine = D[(D.experiment == "expt 1 (6 hpi)") & (D.condition != "PV-WT MOI 1")]
print("check vs dissertation expt1_mt_per_cell.csv: cells %d vs %d; sorted pct_mt max |diff| %.1e; total_counts identical as multisets: %s"
      % (len(mine), len(old), np.abs(np.sort(mine.pct_counts_mt.values) - np.sort(old.pct_counts_mt.values)).max(),
         bool((np.sort(mine.total_counts.values) == np.sort(old.total_counts.values)).all())))
D.to_csv("mt_per_cell_expt1_expt3.csv.gz", index=False)
def summ(g):
    v = g.pct_counts_mt
    return pd.Series({"cells": len(v), "median": v.median(), "q25": v.quantile(.25), "q75": v.quantile(.75),
                      "pct_above_5": 100 * (v > 5).mean(), "pct_above_10": 100 * (v > 10).mean()})
S = D.groupby(["experiment", "inhibitor", "condition"], sort=False).apply(summ).round(2)
S3 = D[D.expt3_floor500 == True].groupby(["experiment", "inhibitor", "condition"], sort=False).apply(summ).round(2)
S3.index = pd.MultiIndex.from_tuples([("expt 3, post-QC + floor",) + i[1:] for i in S3.index])
out = pd.concat([S, S3]); out.to_csv("mt_summary.csv")
print("\nper-cell %mtRNA, all Cell Ranger cells (no filter) unless marked:"); print(out.to_string())
for lab, x in (("expt 1, all 24 samples", D[D.experiment == "expt 1 (6 hpi)"]), ("expt 1 GuHCl arm", D[(D.experiment == "expt 1 (6 hpi)") & (D.inhibitor == "GuHCl")]),
               ("expt 1 hydantoin arm", D[(D.experiment == "expt 1 (6 hpi)") & (D.inhibitor == "hydantoin")]), ("expt 3, all cells", D[D.experiment == "expt 3"])):
    print("%-24s median %.2f | > 10%%: %.1f%%" % (lab, x.pct_counts_mt.median(), 100 * (x.pct_counts_mt > 10).mean()))
