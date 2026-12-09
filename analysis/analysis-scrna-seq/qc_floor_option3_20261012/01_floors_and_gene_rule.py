#!/usr/bin/env python3
"""Option 3 exploration: a genes-per-cell QC floor. scRNA-seq expt 3.
(1) Per-cell QC table for every Cell Ranger cell (17,925; the Fig 3 model input) with the paper's QC flag (expt3.h5ad,
    17,517) and the 19 share-rule cells. (2) Candidate floors: >= 200 genes; >= 500 genes; per sample, log1p(genes) and
    log1p(UMIs) not below median - k*MAD for k = 5 and 3 (lower side only). (3) Cells removed by condition. (4) The AUC gene
    rule (raw AUC >= 100 in any condition; twofold per 1,000 cells vs mock) on the paper's cells minus each floor.
  python3 01_floors_and_gene_rule.py | tee 01_floors_and_gene_rule.out.txt -> cells_qc.csv.gz
"""
import sys, numpy as np, pandas as pd, scanpy as sc
SRC = "~/Desktop/cameron lab/scRNA-seq/txg-macos-v1.3.1/per_sample_outs/"
S = ["30_0_A", "30_0_B", "60_0_A", "60_0_B", "60_30_GuHCl_A", "60_30_GuHCl_B", "60_30_medium_A", "60_30_medium_B",
     "60_60_medium_A", "60_60_medium_B", "mock_A", "mock_B"]
rows = []
for s in S:
    m = sc.read_10x_h5(SRC + s + "/count/sample_filtered_feature_bc_matrix.h5"); m.var_names_make_unique(); X = m.X.tocsr()
    tot = np.asarray(X.sum(1)).ravel(); pv = np.asarray(X[:, m.var_names.get_loc("PV_genome")].todense()).ravel()
    rows.append(pd.DataFrame({"sample_id": s, "barcode": m.obs_names, "total": tot, "genes": np.asarray((X > 0).sum(1)).ravel(),
                              "pct_mt": 100 * np.asarray(X[:, m.var_names.str.startswith("MT-")].sum(1)).ravel() / tot,
                              "PV_share": pv / tot}))
Q = pd.concat(rows, ignore_index=True)
Q["condition"] = Q.sample_id.str[:-2].str.replace("_", "/", n=1).str.replace("_", " ").str.lower()
exec(open("../r254_r262_auc_rule_20261012/auc_rule.py").read().split("ALL = rule(")[0])  # a, cond, X, rule, genes
key = a.obs["sample_id"].astype(str) + "|" + a.obs_names
Q["paper_qc"] = (Q.sample_id + "|" + Q.barcode).isin(set(key))
Q["share19"] = Q.PV_share >= 0.10; assert Q.share19.sum() == 19
def mad_ok(x, k):
    lx = np.log1p(x); med = lx.median(); mad = (lx - med).abs().median()
    return lx >= med - k * mad
Q["f_g200"] = Q.genes >= 200
Q["f_g500"] = Q.genes >= 500
for k in (5, 3):
    ok = pd.Series(True, index=Q.index)
    for s, g in Q.groupby("sample_id"):
        ok[g.index] = mad_ok(g.genes, k) & mad_ok(g.total, k)
    Q["f_mad%d" % k] = ok
FLOORS = ["f_g200", "f_g500", "f_mad5", "f_mad3"]
print("cells: Cell Ranger %d | paper QC %d | share-rule 19 (paper QC keeps %d)" % (len(Q), Q.paper_qc.sum(), (Q.share19 & Q.paper_qc).sum()))
print("\nremoved by each floor, ON TOP OF the paper's QC (cells the paper keeps):")
P = Q[Q.paper_qc]
tab = pd.DataFrame({f: (~P[f]).groupby(P.condition).sum() for f in FLOORS})
tab.loc["total"] = tab.sum(); tab.loc["of the 19"] = [(~P[f] & P.share19).sum() for f in FLOORS]
print(tab.to_string())
print("\nper-sample MAD thresholds (genes): " + "; ".join("%s %.0f/%.0f" % (s, np.expm1(np.log1p(g.genes).median() - 5 * (np.log1p(g.genes) - np.log1p(g.genes).median()).abs().median()),
      np.expm1(np.log1p(g.genes).median() - 3 * (np.log1p(g.genes) - np.log1p(g.genes).median()).abs().median())) for s, g in Q.groupby("sample_id")))
# AUC gene rule on the paper's cells minus each floor (and minus the 19, option 2, for reference)
Qi = Q.set_index(Q.sample_id + "|" + Q.barcode).loc[key.values]
base = rule(np.ones(a.n_obs, bool))
print("\nAUC gene rule (raw AUC >= 100; twofold per 1,000 cells) — induced / reduced / both, and what moves vs the paper's cells:")
print("  %-12s %3d / %2d / %d" % ("paper QC", len(base["up"]), len(base["down"]), len(base["both"])))
for f in ["share19"] + FLOORS:
    keep = (~Qi.share19.values) if f == "share19" else Qi[f].values
    R = rule(keep)
    mv = lambda k: "+%s -%s" % (",".join(sorted(R[k] - base[k])) or "0", ",".join(sorted(base[k] - R[k])) or "0")
    print("  %-12s %3d / %2d / %d | removed %4d | induced %s | reduced %s" % ("excl. 19" if f == "share19" else f, len(R["up"]), len(R["down"]),
          len(R["both"]), (~keep).sum(), mv("up"), mv("down")))
Q.to_csv("cells_qc.csv.gz", index=False)
