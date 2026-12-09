#!/usr/bin/env python3
""": expt 3 at < 20% mtRNA — the cell set and QC counts. 2026-12-06.

QC as the paper's except the mt cut: < 70,000 UMIs, >= 500 genes detected, and < 20% mt (was < 10%). Built from Cell
Ranger's sample-filtered h5s (Gene Expression features only), because the 242 added cells are not in expt3.h5ad.
Checks: (1) the h5s at < 10% give expt3.h5ad's 17,517 cells exactly, and with the floor the 17,476 of
expt3_cells_floor500.csv; (2) for every cell in expt3.h5ad, counts are identical and lognorm (normalize_total 1e4 +
log1p, all 36,602 features) agrees to float32 precision; (3) 's 17,718 cells.
Writes expt3_mt20.h5ad (X = lognorm; layers counts, lognorm; same var as expt3.h5ad), expt3_cells_mt20.csv,
qc_counts_mt20.csv. Read only on every input.

  ~/Library/jupyterlab-desktop/jlab_server/bin/python3 -I 01_expt3_mt20_cells.py | tee 01_expt3_mt20_cells.out.txt
"""
import hashlib, os, numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad, scanpy as sc

HERE = os.path.dirname(os.path.abspath(__file__))
MS = "./"
SRC = "~/Desktop/cameron lab/scRNA-seq/txg-macos-v1.3.1/per_sample_outs/"
TEN = os.path.join(HERE, "../qc_floor_option3_20261012/")
S = ["30_0_A", "30_0_B", "60_0_A", "60_0_B", "60_30_GuHCl_A", "60_30_GuHCl_B", "60_30_medium_A", "60_30_medium_B",
     "60_60_medium_A", "60_60_medium_B", "mock_A", "mock_B"]
MD5 = {MS + "expt3.h5ad": "605787bc44a23b830239043d9f8b4598",
       TEN + "cells_qc.csv.gz": "f8909c89d8d0eb78db93315ac1912017",
       TEN + "expt3_cells_floor500.csv": "2681807742a898b1408ce301639745d6"}
H5 = dict(zip(S, "6a6a1267b3aefe8b271ad09d091aaf40 c4c99cf7be3b799d9023e0de5d92758c ebb283239f749a3770a4d311a5ebf1d6 "
                 "df2dc460441151f8623848b50c5f1b46 4ebe803a022d151009a66bb43a0d712f 3d5c581d4bc43af3f426dc7761c7b0d9 "
                 "140171e144f7a16058fb7b5babfc829d 17f30892077787213dcc09348c496e3e d56b6e8fa4033ee3a6642e1bf6db1a8d "
                 "a2682b9ffb679ac98e5a8c8ce92bea7f a2cc55b1b1bf360d215d9a7c6e00550c 9d8c0915f67b69a80c3040575d831fff".split()))
for s, h in H5.items():
    MD5[SRC + s + "/count/sample_filtered_feature_bc_matrix.h5"] = h


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


for p, h in MD5.items():
    assert md5(p) == h, "input changed on disk: " + p
print("inputs: %d files, md5s as recorded" % len(MD5))

a = ad.read_h5ad(MS + "expt3.h5ad")
assert a.n_obs == 17517
akey = (a.obs["sample_id"].astype(str) + "|" + a.obs_names).values
meta = a.obs[["sample_id", "condition", "condition_display", "sample", "mins_inhib_infxn", "mins_active_infxn",
              "total_time"]].astype({"sample_id": str}).drop_duplicates("sample_id").set_index("sample_id")
assert len(meta) == 12

parts, rows = [], []
for s in S:
    m = sc.read_10x_h5(SRC + s + "/count/sample_filtered_feature_bc_matrix.h5")
    m.var_names_make_unique()
    assert m.var_names.equals(a.var_names)
    X = sp.csr_matrix(m.X).astype(np.float32)
    tot = np.asarray(X.sum(1), dtype=np.float64).ravel()
    ng = np.diff(X.indptr)
    mt = np.asarray(X[:, m.var_names.str.startswith("MT-")].sum(1), dtype=np.float64).ravel()
    pct = 100 * mt / tot
    d = pd.DataFrame({"sample_id": s, "barcode": m.obs_names, "total_counts": tot, "n_genes_by_counts": ng,
                      "total_counts_mt": mt, "pct_counts_mt": pct})
    d["qc10"] = (d.total_counts < 70000) & (d.pct_counts_mt < 10)
    d["keep10"] = d.qc10 & (d.n_genes_by_counts >= 500)
    d["keep20"] = (d.total_counts < 70000) & (d.pct_counts_mt < 20) & (d.n_genes_by_counts >= 500)
    rows.append(d)
    k = d.keep20.values
    parts.append((s, m.obs_names[k], X[k]))
Q = pd.concat(rows, ignore_index=True)
Q["key"] = Q.sample_id + "|" + Q.barcode

# check 1: the < 10% rule reproduces expt3.h5ad and the floor500 cell table
old = pd.read_csv(TEN + "cells_qc.csv.gz")
assert len(Q) == len(old) == 17925
assert (Q.key.values == (old.sample_id + "|" + old.barcode).values).all()
assert np.allclose(Q.pct_counts_mt, old.pct_mt) and (Q.n_genes_by_counts.values == old.genes.values).all()
assert set(Q.key[Q.qc10]) == set(akey), "the < 10% rule does not give expt3.h5ad's cells"
F = pd.read_csv(TEN + "expt3_cells_floor500.csv")
fkey = set((F.sample_id + "|" + F.obs_name)[F.keep_floor500])
assert set(Q.key[Q.keep10]) == fkey and len(fkey) == 17476
print("check 1: < 70,000 UMIs and < 10%% mt give expt3.h5ad's %d cells exactly; with >= 500 genes, the %d of "
      "expt3_cells_floor500.csv" % (Q.qc10.sum(), len(fkey)))

# build the 20% object, expt3.h5ad's sample order, Cell Ranger barcode order within a sample
X = sp.vstack([p[2] for p in parts]).tocsr()
obs = Q[Q.keep20].reset_index(drop=True)
obs = obs.join(meta, on="sample_id")
obs["in_10pct_floor500"] = obs.key.isin(fkey)
tot = X.sum(1).A1.astype(np.float64)
L = sp.diags(1e4 / tot) @ X.astype(np.float64)
L = sp.csr_matrix(L)
L.data = np.log1p(L.data)
L = L.astype(np.float32)
o = obs.set_index("barcode", drop=False)
o.index.name = None
b = ad.AnnData(X=L, obs=o.drop(columns=["key", "qc10", "keep10", "keep20"]), var=a.var.copy(),
               layers={"counts": X, "lognorm": L.copy()})

# check 2: every expt3.h5ad cell kept here matches expt3.h5ad
pos = pd.Series(np.arange(a.n_obs), index=akey)
mine = np.where(obs.key.isin(set(akey)))[0]
src = pos.loc[obs.key.values[mine]].values
dc = abs(sp.csr_matrix(a.layers["counts"][src]) - X[mine]).max()
dl = abs(sp.csr_matrix(a.layers["lognorm"][src]).astype(np.float64) - L[mine].astype(np.float64)).max()
assert dc == 0 and dl < 1e-5, (dc, dl)
for c in ("total_counts", "n_genes_by_counts", "pct_counts_mt"):
    assert np.allclose(a.obs[c].values[src].astype(float), obs[c].values[mine], rtol=1e-5, atol=1e-4), c
print("check 2: the %d expt3.h5ad cells kept here: counts identical, lognorm max |diff| %.1e, obs QC columns equal"
      % (len(mine), dl))

# check 3: 's count
assert b.n_obs == 17718, b.n_obs
print("check 3: %d cells at < 20%% mt (RC89 expects 17,718); %d of them are the 10%% floor500 cells, %d added"
      % (b.n_obs, obs.in_10pct_floor500.sum(), (~obs.in_10pct_floor500).sum()))
assert obs.in_10pct_floor500.sum() == 17476

# QC counts
order = ["mock", "30/0", "60/0", "60/30 guhcl", "60/30 medium", "60/60 medium"]
Q = Q.join(meta, on="sample_id")
T = pd.DataFrame({"cellranger": Q.groupby("sample_id").size(),
                  "qc10_paper": Q.groupby("sample_id").qc10.sum(),
                  "floor500_mt10": Q.groupby("sample_id").keep10.sum(),
                  "floor500_mt20": Q.groupby("sample_id").keep20.sum()})
T["added"] = T.floor500_mt20 - T.floor500_mt10
T["condition"] = meta.loc[T.index, "condition"].values
T = T.loc[sorted(T.index, key=lambda s: (order.index(T.condition[s]), s))]
C = T.groupby("condition", sort=False)[["cellranger", "qc10_paper", "floor500_mt10", "floor500_mt20", "added"]].sum()
C.loc["total"] = C.sum()
print("\ncells by sample:\n" + T.to_string())
print("\ncells by condition:\n" + C.to_string())
mx = obs.loc[~obs.in_10pct_floor500, "pct_counts_mt"]
print("\nadded cells: pct mt %.2f to %.2f (median %.2f); genes median %d; UMIs median %d"
      % (mx.min(), mx.max(), mx.median(), obs.loc[~obs.in_10pct_floor500, "n_genes_by_counts"].median(),
         obs.loc[~obs.in_10pct_floor500, "total_counts"].median()))

out = pd.concat([T.reset_index().rename(columns={"index": "sample_id"}).assign(level="sample"),
                 C.reset_index().rename(columns={"index": "condition"}).assign(level="condition")], ignore_index=True)
out.to_csv(os.path.join(HERE, "qc_counts_mt20.csv"), index=False)
obs[["barcode", "sample_id", "condition", "n_genes_by_counts", "total_counts", "pct_counts_mt",
     "in_10pct_floor500"]].rename(columns={"barcode": "obs_name"}).to_csv(os.path.join(HERE, "expt3_cells_mt20.csv"),
                                                                         index=False)
b.write_h5ad(os.path.join(HERE, "expt3_mt20.h5ad"), compression="gzip")
r = ad.read_h5ad(os.path.join(HERE, "expt3_mt20.h5ad"))
assert r.shape == (17718, 36602) and abs(r.layers["counts"] - X).max() == 0
print("wrote expt3_mt20.h5ad %s, expt3_cells_mt20.csv, qc_counts_mt20.csv; h5ad read back, counts identical" % (r.shape,))
