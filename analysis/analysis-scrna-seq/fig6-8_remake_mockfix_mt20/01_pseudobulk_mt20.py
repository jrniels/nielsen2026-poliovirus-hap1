#!/usr/bin/env python3
""": the host pseudobulks and co-author's size factors behind the Figs 7-9 tests ('s `data/inputs/fig6-8
remake/mockfix/`, 11-10; its "Figs 6-8" are Figs 7-9 since), at < 20% mtRNA. 2026-12-06.
the reference run's 01_pseudobulk.py read per-cell raw tables from an upload path; here the same sums come from this Mac's sources:
  expt 3: the counts layer, per sample, of the 18,902 protein-coding genes (the expt 1 tables' rows, PV_genome left out):
          check10 = expt3.h5ad's floor500 cells (the cells of the per-cell tables, which the reference run summed); mt20 = expt3_mt20.h5ad
  expt 1: the 10-26 raw tables, three hydantoin conditions (10%, or the _mt20 files)
Size factors: the reference run's code, verbatim from `X = np.column_stack` to the end (co-author's median of ratios: reference = genes positive
in all 14 original samples, rescaled to geometric mean 1 over the 14; the Expt 1 mocks scaled to that reference). At 20% the
reference and factors are recomputed the same way from the 20% sums, so co-author's published factors are a check at 10% only.
Writes <run>/pseudobulk.npz and <run>/size_factors.json for the reference run's 02_reproduce_tests.py and 03_mockfix.py (copied unchanged).
Check (check10): every sum equals the reference run's pseudobulk.npz, the factors equal the reference run's size_factors.json and co-author's 14.
  python3 -I 01_pseudobulk_mt20.py | tee 01_pseudobulk_mt20.out.txt
"""
import gzip, csv, hashlib, json, os, sys, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
MS = "./"
SC = "./analysis/analysis-scrna-seq/"
MF = "data/inputs/fig6-8 remake/mockfix/"
MD5 = {MS + "expt3.h5ad": "605787bc44a23b830239043d9f8b4598", MF + "01_pseudobulk.py": "83dfa7054a3e00a8099b0013d49ac248",
       MF + "pseudobulk.npz": "8401b14a7ea426758fb2c847f3b48ca6", MF + "size_factors.json": "48a8bc6b47e3b479482b94bb13eb431a",
       SC + "qc_floor_option3_20261012/expt3_cells_floor500.csv": "2681807742a898b1408ce301639745d6"}
for p, h in MD5.items():
    assert h is None or hashlib.md5(open(p, "rb").read()).hexdigest() == h, "input changed on disk: " + p
PSEUDO_SRC = open(MF + "01_pseudobulk.py").read()
TAIL = PSEUDO_SRC[PSEUDO_SRC.index("ORIG = ["):]          # ORIG, SOURCE_SF and the size-factor code, verbatim
E3S = ["mock_A", "mock_B", "60_0_A", "60_0_B", "60_30_medium_A", "60_30_medium_B", "60_60_medium_A", "60_60_medium_B"]


def build(run, h5ad, keep, suffix):
    pb, ncell, genes = {}, {}, None
    with gzip.open(SC + "expt1_per_cell_tables_20261025/expt1_full_raw_counts_mock_hydantoin%s.csv.gz" % suffix, "rt") as fh:
        rd = csv.reader(fh); next(rd)
        genes = [r[0] for r in rd if r[0] != "PV_genome"]
    assert len(genes) == 18902
    a = ad.read_h5ad(h5ad)
    keep = np.ones(a.n_obs, bool) if keep is None else keep
    sid = a.obs["sample_id"].astype(str).values
    gi = pd.Index(a.var_names).get_indexer(genes); assert (gi >= 0).all()
    C = sp.csr_matrix(a.layers["counts"])
    for s in E3S:
        m = keep & (sid == s)
        pb[s] = np.asarray(C[m][:, gi].sum(axis=0)).ravel().astype(np.int64); ncell[s] = int(m.sum())
    for name in ("PV-UnaG_MOI1_hydantoin", "PV-WT_MOI1_hydantoin", "mock_hydantoin"):   # the reference run's loop body
        with gzip.open(SC + "expt1_per_cell_tables_20261025/expt1_full_raw_counts_%s%s.csv.gz" % (name, suffix), "rt") as fh:
            rd = csv.reader(fh); hdr = next(rd); samples = [h.split(" ")[0] for h in hdr[1:]]
            uniq = sorted(set(samples)); idx = {s: np.array([i for i, x in enumerate(samples) if x == s]) for s in uniq}
            g, rows = [], []
            for r in rd:
                if r[0] == "PV_genome": continue
                g.append(r[0]); rows.append(np.array(r[1:], dtype=np.int64))
            M = np.vstack(rows)
            for s in uniq:
                pb[s] = M[:, idx[s]].sum(1); ncell[s] = len(idx[s])
            assert g == genes, "gene order differs in " + name
    os.makedirs(os.path.join(HERE, run), exist_ok=True)
    cwd = os.getcwd(); os.chdir(os.path.join(HERE, run))
    try:
        exec(compile(TAIL, "01_pseudobulk.py[ORIG = [:]", "exec"), {"np": np, "json": json, "pb": pb, "ncell": ncell, "genes": genes,
                                                                    "print": lambda *x: print("  ", *x)})
    finally:
        os.chdir(cwd)
    return pb, ncell, genes


print("check10:")
F = pd.read_csv(SC + "qc_floor_option3_20261012/expt3_cells_floor500.csv")
pb, nc, genes = build("check10", MS + "expt3.h5ad", F.keep_floor500.values, "")
D = np.load(MF + "pseudobulk.npz", allow_pickle=True)
ref = pd.DataFrame(D["counts"], index=list(D["genes"]), columns=list(D["samples"]))
mine = pd.DataFrame(pb, index=genes)[ref.columns].loc[ref.index]
assert (mine.values == ref.values).all(), "pseudobulk sums differ from the reference run's"
j0 = json.load(open(MF + "size_factors.json")); j1 = json.load(open(os.path.join(HERE, "check10", "size_factors.json")))
d = max(abs(j1["size_factors"][k] - v) / v for k, v in j0["size_factors"].items() if v)
assert d < 1e-12 and j1["n_cells"] == j0["n_cells"] and j1["reference_genes"] == j0["reference_genes"], d
print("check: all 17 x 18,902 sums equal the reference run's pseudobulk.npz; size factors equal the reference run's (max relative %.0e) and co-author's 14 "
      "(%.0e); reference genes %d" % (d, j1["max_rel_dev_vs_source"], j1["reference_genes"]))
print("mt20:")
pb20, nc20, _ = build("mt20", SC + "qc_floor_option3_20261012_mt20/expt3_mt20.h5ad", None, "_mt20")
j2 = json.load(open(os.path.join(HERE, "mt20", "size_factors.json")))
print("20%%: cells %s\nreference genes %d (10%%: %d); size factors 10%% -> 20%%:" % (nc20, j2["reference_genes"], j1["reference_genes"]))
for k in j1["size_factors"]:
    a_, b_ = j1["size_factors"][k], j2["size_factors"][k]
    print("  %-22s %s -> %s" % (k, "%.4f" % a_ if a_ else "None", "%.4f" % b_ if b_ else "None"))
