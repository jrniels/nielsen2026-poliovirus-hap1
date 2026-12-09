#!/usr/bin/env python3
""": step 1 at < 20% mt, for today's Fig 7 C-E stars ('s "Fig 6" is Fig 7 since). 
2026-12-06. Per-sample AUC per 1,000 cells for every gene, the co-author's auc verbatim (sum - (min + max) / 2, float64).
  check10/ the same code on the co-author's inputs (expt3.h5ad floor500 cells; expt 1 10% hydantoin tables): must reproduce
../fig6_moderated_t_20261120/auc_per1000_all_genes_expt{3,1}.csv
  mt20/ expt3_mt20.h5ad (< 20% mt, < 70,000 UMIs, >= 500 genes, all 12 samples); expt 1 _mt20 hydantoin tables
Then the co-author's 02_limma.R, copied unchanged, is run inside each folder (it reads and writes in its working directory).
  python3 -I 01_auc_all_genes_mt20.py | tee 01_auc_all_genes_mt20.out.txt
"""
import hashlib, os, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
MS = "./"
SC = "./analysis/analysis-scrna-seq/"
R49 = SC + "fig6_moderated_t_20261120/"
MD5 = {MS + "expt3.h5ad": "605787bc44a23b830239043d9f8b4598", R49 + "auc_per1000_all_genes_expt3.csv": "8dd4186592e6123bd07b697d225a7840",
       R49 + "auc_per1000_all_genes_expt1.csv": "6037273f6a8d1838c33e57ca3a39e3a5",
       SC + "qc_floor_option3_20261012/expt3_cells_floor500.csv": "2681807742a898b1408ce301639745d6"}
for p, h in MD5.items():
    assert hashlib.md5(open(p, "rb").read()).hexdigest() == h, "input changed on disk: " + p


def auc(M):  # 's, verbatim
    n = M.shape[0]
    s = np.asarray(M.sum(axis=0)).ravel()
    mx = np.asarray(M.max(axis=0).toarray() if sp.issparse(M) else M.max(axis=0)).ravel()
    mn = np.asarray(M.min(axis=0).toarray() if sp.issparse(M) else M.min(axis=0)).ravel()
    return (s - (mn + mx) / 2) / n * 1000, n


def expt3(path, keep):
    a = ad.read_h5ad(path)
    keep = np.ones(a.n_obs, bool) if keep is None else keep
    samp = a.obs["sample_id"].astype(str).values
    X = a.layers["lognorm"]; X = (X.tocsr() if sp.issparse(X) else X).astype(np.float64)
    E, N = {}, {}
    for s in sorted(set(samp[keep])):
        E[s], N[s] = auc(X[keep & (samp == s)])
    return pd.DataFrame(E, index=a.var_names), N


def expt1(suffix):  # the co-author's streaming read
    E, N = {}, {}
    for name in ("mock_hydantoin", "PV-UnaG_MOI1_hydantoin"):
        path = SC + "expt1_per_cell_tables_20261025/expt1_full_normalized_%s%s.csv.gz" % (name, suffix)
        head = pd.read_csv(path, nrows=0).columns[1:]
        lab = np.array([c.split(" ")[0] for c in head]); idx = {s: np.where(lab == s)[0] for s in dict.fromkeys(lab)}
        parts = {s: [] for s in idx}; genes = []
        for ch in pd.read_csv(path, chunksize=4000, index_col=0, dtype={c: np.float64 for c in head}):
            genes += list(ch.index); V = ch.values
            for s, ii in idx.items():
                parts[s].append(auc(V[:, ii].T)[0])
        for s, ii in idx.items():
            E[s] = pd.Series(np.concatenate(parts[s]), index=genes); N[s] = len(ii)
    return pd.DataFrame(E), N


for sub in ("check10", "mt20"):
    os.makedirs(os.path.join(HERE, sub), exist_ok=True)
F = pd.read_csv(SC + "qc_floor_option3_20261012/expt3_cells_floor500.csv")
for sub, (E3, N3), (E1, N1) in (("check10", expt3(MS + "expt3.h5ad", F.keep_floor500.values), expt1("")),
                                 ("mt20", expt3(SC + "qc_floor_option3_20261012_mt20/expt3_mt20.h5ad", None), expt1("_mt20"))):
    E3.round(5).to_csv(os.path.join(HERE, sub, "auc_per1000_all_genes_expt3.csv"))
    E1.round(5).to_csv(os.path.join(HERE, sub, "auc_per1000_all_genes_expt1.csv"))
    print("%s: expt 3 %d genes x %d samples, cells %s; expt 1 %d genes x %d samples, cells %s"
          % (sub, E3.shape[0], E3.shape[1], N3, E1.shape[0], E1.shape[1], N1))
for e in ("3", "1"):
    f = "auc_per1000_all_genes_expt%s.csv" % e
    same = open(os.path.join(HERE, "check10", f), "rb").read() == open(R49 + f, "rb").read()
    if not same:
        A = pd.read_csv(os.path.join(HERE, "check10", f), index_col=0); B = pd.read_csv(R49 + f, index_col=0)
        assert A.shape == B.shape and (A.index == B.index).all() and (A.columns == B.columns).all()
        d = np.abs(A.values - B.values).max()
        assert d <= 1e-5, d
        print("check: %s reproduces the reference's to its 5-dp rounding (max |diff| %.0e)" % (f, d))
    else:
        print("check: %s reproduces the reference's byte for byte" % f)
