#!/usr/bin/env python3
""": Fig 6 C-F on AUC per 1,000 cells, per sample.
Fig 3's method, as in rg14_ifn_prr.py and auc_rule_genes_floor500.csv: per gene, sort the per-cell lognorm values, trapezoid
AUC, divide by cells x 1,000; log2 fold change with +1 against the experiment's own mock. Fig 3's FOS is reproduced first and
the script stops if it does not match. Per 1,000 cells, so RS136's cell-count term (a raw-AUC fold change carries
log2(n_inf/n_mock)) cannot arise. Samples are the ones 's per_sample_values.csv lists for these genes.
Expt 3: manuscript expt3.h5ad, lognorm layer, >= 500-genes floor. Expt 1: expt1_per_cell_tables_20261025 normalized tables
(log1p CP10k), hydantoin arm; 10% mtRNA cutoff (the notebook's primary) and 20% (its variant), labelled per row.
  ~/Library/jupyterlab-desktop/jlab_server/bin/python3 rc47_fig6_auc.py | tee rc47_fig6_auc.out.txt -> rc47_fig6_auc_per1000.csv
"""
import gzip
import numpy as np
import pandas as pd
import anndata as ad
from scipy.integrate import trapezoid

MS = "./"
SC = "./analysis/analysis-scrna-seq/"
E1 = SC + "expt1_per_cell_tables_20261025/expt1_full_normalized_%s%s.csv.gz"
GENES = ["PTGS2", "EZR", "ATF3", "RHOB", "GDF15", "CDKN1A", "SPP1", "ACOT2"]
FIG3 = {"30/0": "30", "60/0": "60", "60/30 guhcl": "90", "60/30 medium": "60+30", "60/60 medium": "60+60"}


def per1000(M):
    """Fig 3's AUC per 1,000 cells; M is cells x genes."""
    n = M.shape[0]
    return trapezoid(np.sort(M, axis=0), np.arange(n), axis=0) / n * 1000, n


S = pd.read_csv(MS + "figure work/fig6-8 remake/inputs/per_sample_values.csv")
S = S[S.gene.isin(GENES)][["experiment", "condition", "sample"]].drop_duplicates().reset_index(drop=True)
print("Fig 6 samples for these genes (from Chat C's per_sample_values.csv):", len(S))

# expt 3 ----------------------------------------------------------------------------------------------------------------
a = ad.read_h5ad(MS + "expt3.h5ad")
F = pd.read_csv(SC + "qc_floor_option3_20261012/expt3_cells_floor500.csv")
assert (F.obs_name.values == a.obs_names.values).all()
keep = F.keep_floor500.values
cond = a.obs["condition"].astype(str).values
scol = [c for c in a.obs.columns if a.obs[c].astype(str).eq("mock_A").any()]
assert len(scol) == 1, ("sample column", scol)
samp = a.obs[scol[0]].astype(str).values
V = list(a.var_names)


def X3(genes, mask):
    M = a.layers["lognorm"][mask][:, [V.index(g) for g in genes]]
    return np.asarray(M.toarray() if hasattr(M, "toarray") else M)


# normalization check: lognorm = log1p(counts / cell total x 10,000), as expt 1's tables are
C = a.layers["counts"] if "counts" in a.layers else a.X
i = np.where(keep)[0][:200]
cnt = np.asarray(C[i].toarray() if hasattr(C, "toarray") else C[i], dtype=float)
ln = np.asarray(a.layers["lognorm"][i].toarray() if hasattr(a.layers["lognorm"], "toarray") else a.layers["lognorm"][i])
dev = np.abs(np.log1p(cnt / cnt.sum(1, keepdims=True) * 1e4) - ln).max()
print("expt 3 lognorm vs log1p CP10k, max abs difference over 200 cells: %.2e" % dev)
assert dev < 1e-4, "expt 3's lognorm is not log1p CP10k"

# 1. reproduce Fig 3's FOS
ref = pd.read_csv(SC + "qc_floor_option3_20261012/auc_rule_genes_floor500.csv").set_index("gene").loc["FOS"]
pm, _ = per1000(X3(["FOS"], keep & (cond == "mock")))
print("\nFig 3's FOS, log2FC per 1,000 vs mock:   reproduced   Fig 3     diff")
worst = 0
for k, nm in FIG3.items():
    pk, _ = per1000(X3(["FOS"], keep & (cond == k)))
    fc = float(np.log2((pk[0] + 1) / (pm[0] + 1))); f3 = float(ref["log2FC_per1000_" + k]); worst = max(worst, abs(fc - f3))
    print("  %-6s %10.6f %10.6f %9.1e" % (nm, fc, f3, fc - f3))
assert worst < 1e-5, "Fig 3's FOS does not reproduce; stopping"
print("  reproduces (max |diff| %.1e)" % worst)

rows = []
mock_pool, _ = per1000(X3(GENES, keep & (cond == "mock")))
s3 = S[S.experiment == "Expt3"]
mock_logs = np.mean([np.log2(per1000(X3(GENES, keep & (samp == s)))[0] + 1) for s in s3[s3.condition == "Mock"]["sample"]], axis=0)
for _, r in s3.iterrows():
    pk, n = per1000(X3(GENES, keep & (samp == r["sample"])))
    for g, v, vm, lm in zip(GENES, pk, mock_pool, mock_logs):
        rows.append({"experiment": "Expt3", "condition": r.condition, "sample": r["sample"], "cell_filter": ">=500 genes",
                     "gene": g, "cells": n, "auc_per_1000": v, "log2fc_vs_pooled_own_mock": np.log2((v + 1) / (vm + 1)),
                     "log2fc_vs_mean_of_own_mock_samples": np.log2(v + 1) - lm})

# expt 1 ----------------------------------------------------------------------------------------------------------------
def read_e1(name, suffix, genes):
    """Rows for `genes` from a wide gene x cell table; returns {sample: cells x genes}."""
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


s1 = S[S.experiment == "Expt1"]
for cut, suffix in (("10%", ""), ("20%", "_mt20")):
    mock = read_e1("mock_hydantoin", suffix, GENES); inf = read_e1("PV-UnaG_MOI1_hydantoin", suffix, GENES)
    both = {**mock, **inf}
    mocks = list(s1[s1.condition == "Mock (Expt 1)"]["sample"])
    pool, _ = per1000(np.vstack([mock[s] for s in mocks]))
    allmock, _ = per1000(np.vstack(list(mock.values())))
    lm = np.mean([np.log2(per1000(mock[s])[0] + 1) for s in mocks], axis=0)
    shift = []
    for _, r in s1.iterrows():
        pk, n = per1000(both[r["sample"]])
        shift.append(np.log2((pk + 1) / (pool + 1)) - np.log2((pk + 1) / (allmock + 1)))
        for g, v, vm, l in zip(GENES, pk, pool, lm):
            rows.append({"experiment": "Expt1", "condition": r.condition, "sample": r["sample"],
                         "cell_filter": "mtRNA <= %s" % cut, "gene": g, "cells": n, "auc_per_1000": v,
                         "log2fc_vs_pooled_own_mock": np.log2((v + 1) / (vm + 1)),
                         "log2fc_vs_mean_of_own_mock_samples": np.log2(v + 1) - l})
    print("expt 1 at %s: mock reference = %s pooled (Fig 6's mocks); adding mock_hyd_b (%d cells) would move every fold "
          "change by at most %.3f" % (cut, " + ".join(mocks), len(mock.get("mock_hyd_b", [])), np.abs(shift).max()))

out = pd.DataFrame(rows)
for c in ("auc_per_1000", "log2fc_vs_pooled_own_mock", "log2fc_vs_mean_of_own_mock_samples"):
    out[c] = out[c].round(4)
out.to_csv("rc47_fig6_auc_per1000.csv", index=False)
print("\nwrote rc47_fig6_auc_per1000.csv: %d rows (%d samples x %d genes, expt 1 at two cutoffs)" % (len(out), len(S), len(GENES)))
pv = out[out.cell_filter.isin([">=500 genes", "mtRNA <= 10%"])].pivot_table(
    index="gene", columns=["experiment", "condition"], values="log2fc_vs_pooled_own_mock", aggfunc="mean").round(2)
print("\nmean log2FC vs pooled own mock, per condition (expt 1 at 10%):"); print(pv.to_string())
