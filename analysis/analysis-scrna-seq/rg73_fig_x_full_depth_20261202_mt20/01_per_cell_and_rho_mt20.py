#!/usr/bin/env python3
""": Fig 6 A-C and S4 (Fig X and Fig SX before) at < 20% mtRNA: the version 2 per-cell table at full
depth and 's rho. 2026-12-06.
Per-cell table: 's 04_per_cell.py for version 2 only, without the down-sampled columns retired (collaborator, 12-02: full
depth). Host UMIs = the 18,902 protein-coding genes; PV UMIs = PV_genome; collaborator's score and fraction on the v2 panel, each
collection against its matched mock (expt 3 mock for the early collections, the 6 h mock for 6 h); measures verbatim.
rho: 's 01_full_depth_rho.py, v2 rows (pspear, p_of and the per-collection and per-replicate loops verbatim), taken,
as took it, on the per-cell CSV as written (scores to 6 significant figures).
  check10/ expt3.h5ad counts on the floor500 cells; expt 1 10% raw tables; the 10% v2 panel (67): must reproduce 's
            per-cell file (every column) and its v2 rows of rg73_rho_full_depth.csv and _by_replicate.csv
  mt20/ expt3_mt20.h5ad; expt 1 _mt20 raw tables; the 20% v2 panel (../rg61_fig_x_20261201_mt20/mt20/, 66 genes)
  ~/Library/jupyterlab-desktop/jlab_server/bin/python3 -I -W ignore 01_per_cell_and_rho_mt20.py | tee 01_per_cell_and_rho_mt20.out.txt
"""
import hashlib, os, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
MS = "./"
SC = "./analysis/analysis-scrna-seq/"
R73 = SC + "rg73_fig_x_full_depth_20261202/"
MD5 = {MS + "expt3.h5ad": "605787bc44a23b830239043d9f8b4598",
       R73 + "rg73_per_cell_fig_x_full_depth_v2.csv.gz": "fdce8f97c1d708c878ec9a304329a032",
       R73 + "rg73_rho_full_depth.csv": "ae0c3a0c86ee10464ac427a2af39009b",
       R73 + "rg73_rho_full_depth_by_replicate.csv": "50fe5c5881e30dd4dcb9422340474f45",
       SC + "rg61_fig_x_20261201/rg61_membership_v2_all_auc.csv": "693e11cf7ba3698c9ee03cdd349bf7fa",
       SC + "qc_floor_option3_20261012/expt3_cells_floor500.csv": "2681807742a898b1408ce301639745d6"}
for p, h in MD5.items():
    assert hashlib.md5(open(p, "rb").read()).hexdigest() == h, "input changed on disk: " + p
ORDER = ["Mock", "60", "60+30", "60+60", "6 h mock", "6 h"]
S3 = {"mock_A": "Mock", "mock_B": "Mock", "60_0_A": "60", "60_0_B": "60", "60_30_medium_A": "60+30", "60_30_medium_B": "60+30",
      "60_60_medium_A": "60+60", "60_60_medium_B": "60+60"}
REF = {"Mock": "Mock", "60": "Mock", "60+30": "Mock", "60+60": "Mock", "6 h mock": "6 h mock", "6 h": "6 h mock"}


def per_cell(h5ad, keep, suffix, P2):
    frames = []
    for name, kp in (("PV-UnaG_MOI1_hydantoin", None), ("mock_hydantoin", ("mock_hyd_a", "mock_hyd_c"))):
        path = SC + "expt1_per_cell_tables_20261025/expt1_full_raw_counts_%s%s.csv.gz" % (name, suffix)
        head = pd.read_csv(path, nrows=0).columns[1:]
        host = np.zeros(len(head)); rows = {}; ngenes = 0
        for ch in pd.read_csv(path, chunksize=3000, index_col=0):
            pv = ch.index == "PV_genome"; ngenes += (~pv).sum()
            host += ch.values[~pv].sum(axis=0)
            for g in ch.index.intersection(P2 + ["PV_genome"]):
                rows[g] = ch.loc[g].values
        assert ngenes == 18902 and set(rows) == set(P2 + ["PV_genome"])
        lab = [c.split(" ") for c in head]
        d = pd.DataFrame({"sample": [l[0] for l in lab], "barcode": [l[1] for l in lab], "host_umis": host, "pv_umis": rows["PV_genome"]})
        for g in P2:
            d[g] = rows[g]
        if kp:
            d = d[d["sample"].isin(kp)]
        frames.append(d)
    e1 = pd.concat(frames, ignore_index=True)
    e1["experiment"] = "expt 1"
    e1["collection"] = np.where(e1["sample"].str.startswith("mock"), "6 h mock", "6 h")
    e1["replicate"] = e1["sample"].str[-1]
    genes_pc = pd.read_csv(SC + "expt1_per_cell_tables_20261025/expt1_full_raw_counts_mock_hydantoin.csv.gz", usecols=[0]).iloc[:, 0]
    genes_pc = [g for g in genes_pc if g != "PV_genome"]; assert len(genes_pc) == 18902
    a = ad.read_h5ad(h5ad)
    keep = np.ones(a.n_obs, bool) if keep is None else keep
    sid = a.obs["sample_id"].astype(str).values
    m = keep & np.isin(sid, list(S3))
    X = a.layers["counts"][m]; X = X.tocsc() if sp.issparse(X) else sp.csc_matrix(X)
    vi = pd.Index(a.var_names)
    host3 = np.asarray(X[:, vi.get_indexer(genes_pc)].sum(axis=1)).ravel()
    e3 = pd.DataFrame({"sample": sid[m], "barcode": a.obs_names[m].values, "host_umis": host3,
                       "pv_umis": np.asarray(X[:, vi.get_loc("PV_genome")].todense()).ravel()})
    sub = np.asarray(X[:, vi.get_indexer(P2)].todense())
    for j, g in enumerate(P2):
        e3[g] = sub[:, j]
    e3["experiment"] = "expt 3"; e3["collection"] = e3["sample"].map(S3); e3["replicate"] = e3["sample"].str[-1]
    D = pd.concat([e3, e1], ignore_index=True)
    D["collection"] = pd.Categorical(D.collection, ORDER, ordered=True)
    D = D.sort_values(["collection", "replicate"], kind="stable").reset_index(drop=True)
    D[P2 + ["host_umis", "pv_umis"]] = D[P2 + ["host_umis", "pv_umis"]].astype(np.int64)
    D["pv_share_pct"] = 100 * D.pv_umis / (D.host_umis + D.pv_umis)

    def measures(df, panel, host):  # 's, verbatim
        x = df[panel].values / host[:, None] * 1e4
        ref = df.collection.map(REF).values
        mm = {r: x[ref == r].mean(axis=0) if False else x[df.collection.values == r].mean(axis=0) for r in ("Mock", "6 h mock")}
        for r in mm:
            assert (mm[r] > 0).all(), [g for g, v in zip(panel, mm[r]) if v == 0]
        rr = x / np.vstack([mm[r] for r in ref])
        score = rr.sum(axis=1) / rr.max(axis=0).sum()
        frac = (df[panel].values >= 1).sum(axis=1) / len(panel)
        return score, frac

    D["score_v2"], D["fraction_v2"] = measures(D, P2, D.host_umis.values.astype(float))
    D["genes_detected_v2"] = (D[P2].values >= 1).sum(axis=1)
    return D


def pspear(y, x, z):  # 's, verbatim
    ry, rx, rz = (stats.rankdata(t) for t in (y, x, z))
    r = np.corrcoef([ry, rx, rz]); a, b, c = r[0, 1], r[0, 2], r[1, 2]
    return (a - b * c) / np.sqrt((1 - b ** 2) * (1 - c ** 2))


def p_of(r, n, k):  # 's, verbatim
    df = n - 2 - k
    return 2 * stats.t.sf(abs(r) * np.sqrt(df / (1 - r ** 2)), df)


def rho(D):  # 's loop, v2 only
    rows, reps = [], []
    v = "v2"
    for c in ORDER:
        s = D[D.collection == c]
        for meas in ("score", "fraction"):
            y = s["%s_%s" % (meas, v)].values
            r_ = stats.spearmanr(y, s.pv_umis).statistic
            prt = pspear(y, s.pv_umis.values, s.host_umis.values)
            within = []
            for rep, t in s.groupby("replicate"):
                yy = t["%s_%s" % (meas, v)].values
                within.append((rep, len(t), stats.spearmanr(yy, t.pv_umis).statistic, pspear(yy, t.pv_umis.values, t.host_umis.values)))
                reps.append(dict(version=v, collection=c, measure=meas, replicate=rep, cells=len(t), rho=within[-1][2],
                                 partial_rho_host_umis_held=within[-1][3]))
            rows.append(dict(version=v, collection=c, measure=meas, cells=len(s),
                             rho=r_, p_rho=p_of(r_, len(s), 0),
                             partial_rho_host_umis_held=prt, p_partial=p_of(prt, len(s), 1),
                             rho_measure_vs_host_umis=stats.spearmanr(y, s.host_umis).statistic,
                             rho_within_replicates_min=min(w[2] for w in within), rho_within_replicates_max=max(w[2] for w in within),
                             partial_within_replicates_min=min(w[3] for w in within), partial_within_replicates_max=max(w[3] for w in within)))
    return pd.DataFrame(rows), pd.DataFrame(reps)


OUT = ["experiment", "collection", "sample", "replicate", "barcode", "host_umis", "pv_umis", "pv_share_pct",
       "genes_detected_v2", "fraction_v2", "score_v2"]
for sub in ("check10", "mt20"):
    os.makedirs(os.path.join(HERE, sub), exist_ok=True)

# check at 10%
v2 = pd.read_csv(SC + "rg61_fig_x_20261201/rg61_membership_v2_all_auc.csv", index_col=0)
F = pd.read_csv(SC + "qc_floor_option3_20261012/expt3_cells_floor500.csv")
D10 = per_cell(MS + "expt3.h5ad", F.keep_floor500.values, "", list(v2.index[v2.member]))
D10[OUT].to_csv(os.path.join(HERE, "check10", "rg73_per_cell_fig_x_full_depth_v2.csv.gz"), index=False, float_format="%.6g")
A = pd.read_csv(os.path.join(HERE, "check10", "rg73_per_cell_fig_x_full_depth_v2.csv.gz"))
B = pd.read_csv(R73 + "rg73_per_cell_fig_x_full_depth_v2.csv.gz")
assert A.equals(B), "per-cell table differs from RG73's"
R10, P10 = rho(A)   # read the per-cell CSV (values to 6 significant figures), so rho is taken on it
old = pd.read_csv(R73 + "rg73_rho_full_depth.csv"); old = old[old.version == "v2"].reset_index(drop=True)
oldr = pd.read_csv(R73 + "rg73_rho_full_depth_by_replicate.csv"); oldr = oldr[oldr.version == "v2"].reset_index(drop=True)
num = [c for c in old.columns if old[c].dtype.kind == "f"]
d1 = np.abs(R10[num].values - old[num].values).max(); d2 = np.abs(P10[["rho", "partial_rho_host_umis_held"]].values - oldr[["rho", "partial_rho_host_umis_held"]].values).max()
assert (R10.cells.values == old.cells.values).all() and d1 < 1e-12 and d2 < 1e-12, (d1, d2)
print("check: at 10%% the per-cell table equals RG73's (%d cells, every column) and the v2 rho rows equal RG73's (max |diff| %.0e, %.0e)"
      % (len(A), d1, d2))

# 20%
v20 = pd.read_csv(SC + "rg61_fig_x_20261201_mt20/mt20/rg61_membership_v2_all_auc.csv", index_col=0)
P20 = list(v20.index[v20.member])
D20 = per_cell(SC + "qc_floor_option3_20261012_mt20/expt3_mt20.h5ad", None, "_mt20", P20)
n = D20.collection.value_counts().reindex(ORDER)
print("20%%: v2 panel %d genes; cells %s" % (len(P20), dict(n)))
assert list(n) == [2969, 2937, 2668, 3537, 2452, 4840], list(n)
D20[OUT].to_csv(os.path.join(HERE, "mt20", "rg73_per_cell_fig_x_full_depth_v2.csv.gz"), index=False, float_format="%.6g")
R20, P20r = rho(pd.read_csv(os.path.join(HERE, "mt20", "rg73_per_cell_fig_x_full_depth_v2.csv.gz")))   # as: from the CSV
R20.to_csv(os.path.join(HERE, "mt20", "rg73_rho_full_depth.csv"), index=False)
P20r.to_csv(os.path.join(HERE, "mt20", "rg73_rho_full_depth_by_replicate.csv"), index=False)
cmp = R20.merge(R10, on=["collection", "measure"], suffixes=("_20", "_10"))
print("\nv2, every cell, full depth: rho vs PV UMIs and partial rho (host UMIs held), 10% -> 20%:")
for r in cmp.itertuples():
    print("  %-8s %-8s n %5d -> %5d | rho %+.3f -> %+.3f | partial %+.3f -> %+.3f (p %.1e)" % (
        r.collection, r.measure, r.cells_10, r.cells_20, r.rho_10, r.rho_20, r.partial_rho_host_umis_held_10,
        r.partial_rho_host_umis_held_20, r.p_partial_20))
print("\nhost UMIs per cell (colour scale), 20%%: range %d to %d over %d cells" % (D20.host_umis.min(), D20.host_umis.max(), len(D20)))
print("wrote mt20/rg73_per_cell_fig_x_full_depth_v2.csv.gz, mt20/rg73_rho_full_depth.csv, mt20/rg73_rho_full_depth_by_replicate.csv")
