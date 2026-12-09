#!/usr/bin/env python3
""": Fig 5's AUC temporal classes at < 20% mt. 2026-12-06.

The 20% counterpart of 's `manuscript 2026/figure work/fig5 auc refit/fig5_auc_refit.py` (11-10), whose method is run
here verbatim: its text from `FLOOR = 10` to the end is executed unchanged (pool: mean AUC per 1,000 cells >= 10 over the
eight samples; log2(AUC per 1,000 + 1) per replicate; moderated t with the abundance-binned prior, and the constant prior as
its sensitivity; six contrasts, one global BH; collaborator's class rules, q < 0.05).
Only the input differs: instead of reading the per-sample sums, minima and maxima from `Figure S3 data.xlsx` (its headers
changed with the 12-06 US spelling), each gene's raw AUC per sample is computed from the cells as the refit defines it,
sum - (min + max) / 2 of lognorm over the sample's analysed cells (= the sorted trapezoid), for the workbook's genes: the
18,902 protein-coding genes (PCREF, as auc_rule.py; asserted equal to the workbook's gene column).
Samples: mock, 60/0, 60/30 medium, 60/60 medium, A and B.
Check: on expt3.h5ad's 10% floor500 cells this reproduces fig5_auc_classes.tsv and fig5_auc_classes_constant_prior.tsv
(pool, every class, every printed value). Then expt3_mt20.h5ad. Writes into mt20/ (and the check into check10/).

  ~/Library/jupyterlab-desktop/jlab_server/bin/python3 -I 01_fig5_auc_classes_mt20.py | tee 01_fig5_auc_classes_mt20.out.txt
"""
import csv, hashlib, io, math, os, sys, contextlib
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
from scipy import special, stats, optimize

HERE = os.path.dirname(os.path.abspath(__file__))
MS = "./"
F5 = MS + "figure work/fig5 auc refit/"
CRAIG = MS + "Nielsen_Figure10_Analysis/sources/Table_S3_Temporally_Resolved_Genes.csv"
S3X = MS + "current/Figure S3/data curated for craig/Figure S3 data.xlsx"
PCREF = "~/Desktop/cameron lab/fos 2025/paper figures/drafts/every cell x every protein coding gene.csv"
SC = os.path.join(HERE, "..")
MD5 = {MS + "expt3.h5ad": "605787bc44a23b830239043d9f8b4598", F5 + "fig5_auc_refit.py": "e4cbca1ee88a20125555a663ff19806b",
       F5 + "fig5_auc_classes.tsv": "28153791be398a1b33d177ab09a1fefd",
       F5 + "fig5_auc_classes_constant_prior.tsv": "55b0f0b64916b2dc28793be0b3cf8faf", CRAIG: "c9a42fac64575df784680f04c4903128",
       SC + "/qc_floor_option3_20261012/expt3_cells_floor500.csv": "2681807742a898b1408ce301639745d6",
       S3X: "96d9ee7b67df4a9dc6e8980c22fdda5e"}


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


for p, hh in MD5.items():
    assert md5(p) == hh, "input changed on disk: " + p
REFIT = open(F5 + "fig5_auc_refit.py").read()
TAIL = REFIT[REFIT.index("FLOOR = 10"):]
C = ["Mock", "60 min", "60 + 30 min", "60 + 60 min"]; K = ["mock", "60", "60+30", "60+60"]
S = [f"{c} {ab}" for c in C for ab in "ab"]
import openpyxl
_wb = openpyxl.load_workbook(S3X, read_only=True, data_only=True)
_r = _wb["raw - per-sample sums"].iter_rows(values_only=True); next(_r)
WBG = [r[0] for r in _r if r[0]]
PC = set(pd.read_csv(PCREF, nrows=0, low_memory=False).columns.str.strip())
SID = dict(zip(S, ["mock_A", "mock_B", "60_0_A", "60_0_B", "60_30_medium_A", "60_30_medium_B", "60_60_medium_A", "60_60_medium_B"]))


def sample_auc(path, mask=None):
    a = ad.read_h5ad(path)
    host = np.isin(a.var_names.to_numpy(), list(PC))
    assert host.sum() == 18902 and set(a.var_names[host]) == set(WBG), "protein-coding set differs from the workbook's"
    names = a.var_names[host].to_numpy()
    sid = a.obs["sample_id"].astype(str).values
    if mask is None:
        mask = np.ones(a.n_obs, bool)
    L = sp.csr_matrix(a.layers["lognorm"])[:, np.where(host)[0]]
    cells, raw = {}, {}
    for s in S:
        rows = np.where(mask & (sid == SID[s]))[0]
        X = L[rows].tocsc().astype(np.float64)
        n = len(rows)
        tot = np.asarray(X.sum(0)).ravel()
        mx = X.max(axis=0).toarray().ravel()
        nnz = np.diff(X.indptr)
        mn = np.where(nnz < n, 0.0, X.min(axis=0).toarray().ravel())   # values are >= 0; a zero cell makes the minimum 0
        cells[s], raw[s] = n, tot - (mn + mx) / 2
    rawauc = {g: [raw[s][i] for s in S] for i, g in enumerate(names)}
    return cells, rawauc


def refit(cells, rawauc, out, trend):
    os.environ["TREND"] = "1" if trend else "0"
    ns = {"np": np, "math": math, "csv": csv, "os": os, "special": special, "stats": stats, "optimize": optimize,
          "cells": cells, "rawauc": rawauc, "S": S, "K": K, "C": C, "craig_csv": CRAIG, "out": out}
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        exec(compile(TAIL, "fig5_auc_refit.py[FLOOR = 10:]", "exec"), ns)
    return buf.getvalue()


def compare(mine, ref):
    A = pd.read_csv(mine, sep="\t", comment="#"); B = pd.read_csv(ref, sep="\t", comment="#")
    assert list(A.gene) == list(B.gene), "pool differs"
    assert (A.auc_class.fillna("") == B.auc_class.fillna("")).all() and (A.craig_class.fillna("") == B.craig_class.fillna("")).all()
    num = [c for c in A.columns if c not in ("gene", "auc_class", "craig_class")]
    nd = int((np.abs(A[num].values - B[num].values) > 1e-12).sum())
    rel = np.nanmax(np.abs(A[num].values - B[num].values) / np.maximum(np.abs(B[num].values), 1e-3))
    h1, h2 = open(mine).readline(), open(ref).readline()
    return len(A), nd, rel, h1 == h2


F = pd.read_csv(SC + "/qc_floor_option3_20261012/expt3_cells_floor500.csv")
c10, r10 = sample_auc(MS + "expt3.h5ad", F.keep_floor500.values)
print("10%% cells per sample: %s" % ", ".join("%s %d" % (s, c10[s]) for s in S))
for trend, name in ((True, "fig5_auc_classes.tsv"), (False, "fig5_auc_classes_constant_prior.tsv")):
    o = refit(c10, r10, os.path.join(HERE, "check10"), trend)
    n, nd, rel, hdr = compare(os.path.join(HERE, "check10", name), F5 + name)
    print("check %s: pool %d genes and every class equal; printed values differing in the last digit: %d (max relative %.1e); "
          "header line %s" % (name, n, nd, rel, "identical" if hdr else "differs"))
    assert rel < 2e-3
    print("  " + o.strip().replace("\n", "\n  "))

c20, r20 = sample_auc(os.path.join(SC, "qc_floor_option3_20261012_mt20/expt3_mt20.h5ad"))
print("\n20%% cells per sample: %s (total %d)" % (", ".join("%s %d" % (s, c20[s]) for s in S), sum(c20.values())))
for trend in (True, False):
    o = refit(c20, r20, os.path.join(HERE, "mt20"), trend)
    print(("abundance-binned prior (as Fig 5):" if trend else "constant prior (sensitivity):") + "\n  " + o.strip().replace("\n", "\n  "))
A = pd.read_csv(os.path.join(HERE, "mt20", "fig5_auc_classes.tsv"), sep="\t", comment="#").set_index("gene")
B = pd.read_csv(F5 + "fig5_auc_classes.tsv", sep="\t", comment="#").set_index("gene")
both = A.index.intersection(B.index)
x = pd.crosstab(B.loc[both, "auc_class"].fillna("-"), A.loc[both, "auc_class"].fillna("-"), rownames=["10%"], colnames=["20%"])
print("\nclasses, 10%% (rows) vs 20%% (columns), %d genes in both pools (pool 10%% %d, 20%% %d):\n%s"
      % (len(both), len(B), len(A), x.to_string()))
mv = [(g, B.auc_class.get(g, "out of pool"), A.auc_class.get(g, "out of pool")) for g in sorted(set(A.index) | set(B.index))]
mv = [(g, "-" if pd.isna(b) else b, "-" if pd.isna(a) else a) for g, b, a in mv]
mv = [m for m in mv if m[1] != m[2] and not (m[1] in ("-", "out of pool") and m[2] in ("-", "out of pool"))]
pd.DataFrame(mv, columns=["gene", "class_10pct", "class_20pct"]).to_csv(os.path.join(HERE, "mt20", "class_changes_mt20.csv"), index=False)
print("genes whose class changes: %d (mt20/class_changes_mt20.csv)" % len(mv))
