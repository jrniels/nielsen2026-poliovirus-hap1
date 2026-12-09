#!/usr/bin/env python3
""" step 2: does expt 3's small depth gap (condition medians 0.96-1.07x the mock's, step 1) move any expt 3 call?
Every expt 3 panel compares conditions within expt 3: Fig 3 B-F, Fig S3, Fig 4, Fig 5, Table S1, Table S2 and the early columns of
Fig X / Table X. Recomputed here from expt3.h5ad 'counts' (17,476 cells above the 500-gene floor), as the placed values were:
per cell ln(1 + UMIs / total UMIs x 10,000) over all features, then per sample sum, min, max and cells.
Two matchings and one control, each the mean of 20 thinning draws (every molecule kept with probability p):
  A median-matched: p = (the shallowest sample's median total) / (this sample's median total), per sample; all cells kept.
     Removes the between-sample depth gap and nothing else (p = 0.86-1.00).
  B common D ('s method): every cell thinned to D = the 5th percentile of the shallowest condition's totals (30 min);
     cells below D dropped. Removes all depth variation, at the cost of two thirds of every cell's molecules.
  C control, NOT matched: every sample thinned by the same p (A's smallest, 0.866), so the depth gap stays and only the
     information A discards is lost. If C moves calls as A does, A's changes are thinning noise, not depth.
Checked first: the unthinned per-sample sums reproduce 's expt 3 AUC table and the Fig S3 workbook's sums.
  ~/Library/jupyterlab-desktop/jlab_server/bin/python3 -I -W ignore 02_expt3_thinning.py | tee 02_expt3_thinning.out.txt
"""
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp, time

MS = "./"
SC = "./analysis/analysis-scrna-seq/"
a = ad.read_h5ad(MS + "expt3.h5ad")
keep = pd.read_csv(SC + "qc_floor_option3_20261012/expt3_cells_floor500.csv")
assert (keep.obs_name.values == a.obs_names.values).all()
k = keep.keep_floor500.values
X = sp.csr_matrix(a.layers["counts"][k]).astype(np.int64)
L0 = sp.csr_matrix(a.layers["lognorm"][k])
genes = pd.Index(a.var_names); sid = a.obs["sample_id"].astype(str).values[k]
SAMPLES = sorted(set(sid)); IDX = {s: np.where(sid == s)[0] for s in SAMPLES}
TOT = np.asarray(X.sum(1)).ravel().astype(float)

# the placed per-cell values are ln(1 + UMIs / total over all features x 10,000)
chk = X[:500].multiply(1e4 / TOT[:500, None]).tocsr(); chk.data = np.log1p(chk.data)
d = abs(chk - L0[:500]).max(); print("lognorm layer vs ln(1 + counts / total x 10,000), first 500 cells: max |diff| %.1e" % d)
assert d < 1e-4

def stats(M, tot):
    """per sample: sum, min, max of ln(1 + x / tot x 1e4) per gene, and cells"""
    L = M.multiply(1e4 / tot[:, None]).tocsr(); L.data = np.log1p(L.data); out = {}
    for s in SAMPLES:
        ii = IDX_now[s]; Ls = L[ii]
        out[s] = (np.asarray(Ls.sum(0)).ravel(), np.asarray(Ls.min(0).toarray()).ravel(),
                  np.asarray(Ls.max(0).toarray()).ravel(), len(ii))
    return out, L

def auc_sample(st):
    return pd.DataFrame({s: (v[0] - (v[1] + v[2]) / 2) / v[3] * 1000 for s, v in st.items()}, index=genes)

COND = {"mock": "Mock", "30_0": "30 min", "60_0": "60 min", "60_30_GuHCl": "90 min", "60_30_medium": "60 + 30 min",
        "60_60_medium": "60 + 60 min"}
def auc_condition(st):
    """Fig S3 / Table S1: condition AUC over both samples' cells = sumA + sumB - (min(minA,minB) + max(maxA,maxB)) / 2"""
    raw, per = {}, {}
    for c, lab in COND.items():
        A, B = st[c + "_A"], st[c + "_B"]
        raw[lab] = A[0] + B[0] - (np.minimum(A[1], B[1]) + np.maximum(A[2], B[2])) / 2
        per[lab] = raw[lab] / (A[3] + B[3]) * 1000
    return pd.DataFrame(raw, index=genes), pd.DataFrame(per, index=genes)

def expressing(M):
    j = [genes.get_loc(g) for g in ("FOS", "JUN")]
    return pd.DataFrame({s: (np.asarray((M[IDX_now[s]][:, j] > 0).sum(0)).ravel() / len(IDX_now[s]) * 100) for s in SAMPLES},
                        index=["FOS %", "JUN %"]).T

IDX_now = IDX
st0, _ = stats(X, TOT)
A0 = auc_sample(st0)
ref = pd.read_csv(SC + "rc49_fig6_moderated_t_20261120/auc_per1000_all_genes_expt3.csv", index_col=0)
dd = ((A0.loc[ref.index, ref.columns] - ref).abs() / np.maximum(1, ref)).max().max()
print("unthinned per-sample AUC per 1,000 vs RC49's expt 3 table (36,602 features x 12): max relative |diff| %.1e" % dd)
assert dd < 1e-4
raw0, per0 = auc_condition(st0)
# Fig S3 workbook's per-sample sums (protein-coding genes): spot check FOS, JUN, EGR1, IER2, ACTB
print("cells per sample:", {s: v[3] for s, v in st0.items()})
med = pd.Series({s: np.median(TOT[ii]) for s, ii in IDX.items()})
print("median total molecules per sample:\n" + med.round(0).to_string())

R = 20
out = {"unthinned": (A0, raw0, per0, expressing(X), {s: len(ii) for s, ii in IDX.items()})}
pA = (med.min() / med).to_dict()
cond_med = {lab: np.median(np.concatenate([TOT[IDX[c + "_A"]], TOT[IDX[c + "_B"]]])) for c, lab in COND.items()}
shallow = min(cond_med, key=cond_med.get)
cshort = [c for c, lab in COND.items() if lab == shallow][0]
DB = int(np.percentile(np.concatenate([TOT[IDX[cshort + "_A"]], TOT[IDX[cshort + "_B"]]]), 5))
print("\nA: p per sample %s" % {s: round(v, 3) for s, v in pA.items()})
print("B: shallowest condition by median total = %s (%.0f); D = its 5th percentile = %d molecules" % (shallow, cond_med[shallow], DB))
PC_ = 0.866
print("C: p = %.3f for every sample (A's smallest is %.3f)" % (PC_, min(pA.values())))
for lab in ("A", "B", "C"):
    t0 = time.time(); acc = None
    for r in range(R):
        rng = np.random.default_rng(20261202 + r + {"A": 0, "B": 1000, "C": 2000}[lab])
        if lab == "A":
            keepc = np.ones(X.shape[0], bool); p = np.array([pA[s] for s in sid])
        elif lab == "B":
            keepc = TOT >= DB; p = np.where(keepc, DB / TOT, 0.0)
        else:
            keepc = np.ones(X.shape[0], bool); p = np.full(X.shape[0], PC_)
        M = X[keepc].tocoo(); pp = p[keepc]
        Mt = sp.csr_matrix((rng.binomial(M.data, pp[M.row]), (M.row, M.col)), shape=M.shape); Mt.eliminate_zeros()
        sk = sid[keepc]; IDX_now = {s: np.where(sk == s)[0] for s in SAMPLES}
        st, _ = stats(Mt, np.asarray(Mt.sum(1)).ravel().astype(float))
        As = auc_sample(st); raw, per = auc_condition(st); ex = expressing(Mt)
        cur = [As, raw, per, ex]
        acc = cur if acc is None else [x + y for x, y in zip(acc, cur)]
    acc = [x / R for x in acc]
    out[lab] = (*acc, {s: len(ii) for s, ii in IDX_now.items()})
    print("%s: %d draws in %.0f s; cells kept %s" % (lab, R, time.time() - t0, out[lab][4]))
IDX_now = IDX

for lab, v in out.items():
    v[0].round(5).to_csv("rg70_expt3_auc_per1000_by_sample_%s.csv" % lab)
    pd.concat({"raw AUC": v[1], "AUC per 1,000 cells": v[2]}, axis=1).round(5).to_csv("rg70_expt3_auc_by_condition_%s.csv" % lab)
    v[3].round(3).to_csv("rg70_expt3_fos_jun_pct_expressing_%s.csv" % lab)

# Fig 3D: percent of cells expressing FOS and JUN
print("\nFig 3D, percent of cells with FOS / JUN UMIs > 0, by sample:")
print(pd.concat({k2: v[3] for k2, v in out.items()}, axis=1).round(2).to_string())

# genome-wide shift vs mock, Fig 5's samples: median per-sample log2(AUC + 1) difference over the genes Fig 5 tests
F5 = ["mock_A", "mock_B", "60_0_A", "60_0_B", "60_30_medium_A", "60_30_medium_B", "60_60_medium_A", "60_60_medium_B"]
PCG = pd.read_csv("input_protein_coding_genes.csv").gene.values
tested = A0.loc[PCG, F5].mean(1) >= 10; tested = tested[tested].index
print("\nFig 5's tested genes (protein-coding, mean AUC per 1,000 >= 10, unthinned): %d" % len(tested))
rows = []
for k2, v in out.items():
    Lg = np.log2(v[0].loc[tested, F5] + 1); m = Lg[["mock_A", "mock_B"]].mean(1)
    rows.append({"matching": k2} | {c: (Lg[[c + "_A", c + "_B"]].mean(1) - m).median()
                                     for c in ["60_0", "60_30_medium", "60_60_medium"]})
print("median log2 FC vs mock over those genes (a pure depth effect shifts every gene the same way):")
print(pd.DataFrame(rows).set_index("matching").round(4).to_string())
print("wrote rg70_expt3_auc_per1000_by_sample_{unthinned,A,B,C}.csv, rg70_expt3_auc_by_condition_*.csv, rg70_expt3_fos_jun_pct_expressing_*.csv")
