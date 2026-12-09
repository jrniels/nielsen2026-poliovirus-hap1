#!/usr/bin/env python3
""": the co-author's per-sample AUC per 1,000 cells at < 20% mt, for today's Fig 7 C-E ( renumbering: 's
"Fig 6" is Fig 7; `build_fig6.py` writes Figure 7). 2026-12-06.
Same genes, samples, AUC and fold-change columns as../fig6_auc_20261120/. Expt 3:
expt3_mt20.h5ad (< 20% mt, < 70,000 UMIs, >= 500 genes). Expt 1: the 10-26 _mt20 normalized tables, hydantoin arm.
Checks: per1000 and the row builders, run on the 10% expt 3 cells, reproduce the co-author's expt 3 rows (to its 4-dp rounding);
the expt 1 rows at 20% reproduce the co-author's own "mtRNA <= 20%" rows; Fig 3's FOS reproduces at 20%
(../qc_floor_option3_20261012_mt20/auc_rule_genes_floor500_mt20.csv). Writes fig6_auc_per1000_mt20.csv.
  python3 -I fig6_auc_mt20.py | tee fig6_auc_mt20.out.txt
"""
import gzip, hashlib, os, numpy as np, pandas as pd, anndata as ad
from scipy.integrate import trapezoid

HERE = os.path.dirname(os.path.abspath(__file__))
MS = "./"
SC = "./analysis/analysis-scrna-seq/"
E1 = SC + "expt1_per_cell_tables_20261025/expt1_full_normalized_%s%s.csv.gz"
PSV = "data/inputs/fig6-8 remake/inputs/per_sample_values.csv"
FIG6_REF = SC + "fig6_auc_20261120/fig6_auc_per1000.csv"
MD5 = {MS + "expt3.h5ad": "605787bc44a23b830239043d9f8b4598", PSV: "4c9b5304fb8b7a4c60ec57b79832b403",
       FIG6_REF: "5d796ae6fbd5e2c442a7be33f67f4805",
       SC + "qc_floor_option3_20261012/expt3_cells_floor500.csv": "2681807742a898b1408ce301639745d6"}
for p, h in MD5.items():
    assert hashlib.md5(open(p, "rb").read()).hexdigest() == h, "input changed on disk: " + p
GENES = ["PTGS2", "EZR", "ATF3", "RHOB", "GDF15", "CDKN1A", "SPP1", "ACOT2"]
FIG3 = {"30/0": "30", "60/0": "60", "60/30 guhcl": "90", "60/30 medium": "60+30", "60/60 medium": "60+60"}
COLS = ["auc_per_1000", "log2fc_vs_pooled_own_mock", "log2fc_vs_mean_of_own_mock_samples"]


def per1000(M):  # 's, verbatim
    n = M.shape[0]
    return trapezoid(np.sort(M, axis=0), np.arange(n), axis=0) / n * 1000, n


S = pd.read_csv(PSV)
S = S[S.gene.isin(GENES)][["experiment", "condition", "sample"]].drop_duplicates().reset_index(drop=True)
R = pd.read_csv(FIG6_REF)


def expt3_rows(path, keep, label, rule_csv):
    a = ad.read_h5ad(path)
    keep = np.ones(a.n_obs, bool) if keep is None else keep
    cond = a.obs["condition"].astype(str).values
    samp = a.obs["sample_id"].astype(str).values
    V = list(a.var_names)
    X3 = lambda genes, mask: np.asarray(a.layers["lognorm"][mask][:, [V.index(g) for g in genes]].toarray())
    ref = pd.read_csv(rule_csv).set_index("gene").loc["FOS"]
    pm, _ = per1000(X3(["FOS"], keep & (cond == "mock")))
    worst = max(abs(float(np.log2((per1000(X3(["FOS"], keep & (cond == k)))[0][0] + 1) / (pm[0] + 1)))
                    - float(ref["log2FC_per1000_" + k])) for k in FIG3)
    assert worst < 1e-5, "Fig 3's FOS does not reproduce"
    rows = []
    mock_pool, _ = per1000(X3(GENES, keep & (cond == "mock")))
    s3 = S[S.experiment == "Expt3"]
    mock_logs = np.mean([np.log2(per1000(X3(GENES, keep & (samp == s)))[0] + 1) for s in s3[s3.condition == "Mock"]["sample"]], axis=0)
    for _, r in s3.iterrows():
        pk, n = per1000(X3(GENES, keep & (samp == r["sample"])))
        for g, v, vm, lm in zip(GENES, pk, mock_pool, mock_logs):
            rows.append({"experiment": "Expt3", "condition": r.condition, "sample": r["sample"], "cell_filter": label,
                         "gene": g, "cells": n, "auc_per_1000": v, "log2fc_vs_pooled_own_mock": np.log2((v + 1) / (vm + 1)),
                         "log2fc_vs_mean_of_own_mock_samples": np.log2(v + 1) - lm})
    return pd.DataFrame(rows), worst


def read_e1(name, suffix, genes):  # 's, verbatim
    with gzip.open(E1 % (name, suffix), "rt") as fh:
        head = fh.readline().rstrip("\n").split(",")[1:]
        got = {}
        for line in fh:
            g, rest = line.split(",", 1)
            if g in genes:
                got[g] = np.array(rest.rstrip("\n").split(","), dtype=float)
                if len(got) == len(genes):
                    break
    assert set(got) == set(genes), (name, set(genes) - set(got))
    lab = np.array([c.split(" ")[0] for c in head])
    M = np.column_stack([got[g] for g in genes])
    return {s: M[lab == s] for s in dict.fromkeys(lab)}


def expt1_rows(cut, suffix):  # the co-author's loop body
    rows = []
    s1 = S[S.experiment == "Expt1"]
    mock = read_e1("mock_hydantoin", suffix, GENES); inf = read_e1("PV-UnaG_MOI1_hydantoin", suffix, GENES)
    both = {**mock, **inf}
    mocks = list(s1[s1.condition == "Mock (Expt 1)"]["sample"])
    pool, _ = per1000(np.vstack([mock[s] for s in mocks]))
    lm = np.mean([np.log2(per1000(mock[s])[0] + 1) for s in mocks], axis=0)
    for _, r in s1.iterrows():
        pk, n = per1000(both[r["sample"]])
        for g, v, vm, l in zip(GENES, pk, pool, lm):
            rows.append({"experiment": "Expt1", "condition": r.condition, "sample": r["sample"],
                         "cell_filter": "mtRNA <= %s" % cut, "gene": g, "cells": n, "auc_per_1000": v,
                         "log2fc_vs_pooled_own_mock": np.log2((v + 1) / (vm + 1)),
                         "log2fc_vs_mean_of_own_mock_samples": np.log2(v + 1) - l})
    return pd.DataFrame(rows)


def agree(mine, cell_filter):
    ref = R[R.cell_filter == cell_filter].reset_index(drop=True)
    m = mine.copy(); m[COLS] = m[COLS].round(4)
    assert list(ref.columns) == list(m.columns) and len(ref) == len(m)
    for c in ("experiment", "condition", "sample", "gene", "cells"):
        assert (ref[c].astype(str).values == m[c].astype(str).values).all(), c
    d = np.abs(ref[COLS].values - m[COLS].values).max()
    assert d < 2e-4, d   # one unit in the co-author's 4th decimal (the co-author's expt 3 ran in float32)
    return d


F = pd.read_csv(SC + "qc_floor_option3_20261012/expt3_cells_floor500.csv")
e3_10, w10 = expt3_rows(MS + "expt3.h5ad", F.keep_floor500.values, ">=500 genes", SC + "qc_floor_option3_20261012/auc_rule_genes_floor500.csv")
print("check: expt 3 at 10%% reproduces the reference's rows (max |diff| %.1e at 4 dp; FOS vs Fig 3 %.1e)" % (agree(e3_10, ">=500 genes"), w10))
e1_20 = expt1_rows("20%", "_mt20")
print("check: expt 1 at 20%% reproduces the reference's own 'mtRNA <= 20%%' rows (max |diff| %.1e)" % agree(e1_20, "mtRNA <= 20%"))
e3_20, w20 = expt3_rows(SC + "qc_floor_option3_20261012_mt20/expt3_mt20.h5ad", None, ">=500 genes, mtRNA < 20%",
                        SC + "qc_floor_option3_20261012_mt20/auc_rule_genes_floor500_mt20.csv")
print("20%%: Fig 3's FOS reproduces from auc_rule_genes_floor500_mt20.csv (max |diff| %.1e)" % w20)
out = pd.concat([e3_20, e1_20], ignore_index=True)
for c in COLS:
    out[c] = out[c].round(4)
out.to_csv(os.path.join(HERE, "fig6_auc_per1000_mt20.csv"), index=False)
cmp = out[out.experiment == "Expt3"].merge(R[R.cell_filter == ">=500 genes"], on=["sample", "gene"], suffixes=("_20", "_10"))
cmp["d"] = cmp.log2fc_vs_mean_of_own_mock_samples_20 - cmp.log2fc_vs_mean_of_own_mock_samples_10
print("\nexpt 3, plotted value (log2 AUC per 1,000 + 1 minus the mock mean), 20% minus 10%, largest per gene:")
print(cmp.groupby("gene").d.apply(lambda x: x.abs().max()).round(3).to_string())
print("\nwrote fig6_auc_per1000_mt20.csv: %d rows (expt 3 at 20%%, expt 1 at 20%%)" % len(out))
