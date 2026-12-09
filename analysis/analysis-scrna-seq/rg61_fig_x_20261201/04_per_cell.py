#!/usr/bin/env python3
""" step 4: the per-cell table for Fig X A-C and Fig SX, collaborator's two per-cell measures, their Spearman rho against PV RNA,
and the depth check (brief items 3-5).
Cells: expt 3 (expt3.h5ad 'counts', >= 500-genes floor) Mock, 60, 60+30, 60+60, two replicates each; expt 1 (10% mtRNA tables)
6 h stock 1 (PV-UnaG_hiMOI_Hyd_A-C) and, new, the 6 h mock (mock_hyd_a + mock_hyd_c; mock_hyd_b's 81 cells excluded as everywhere).
Host UMIs = the 18,902 protein-coding genes (the rows of the per-cell tables collaborator was sent); PV UMIs = PV_genome.
Genes: union of version 1's and version 2's members (03_membership.py), as RNA-seq symbols (CDC50A is TMEM30A).
Down-sampled columns: each cell binomially thinned to one common host depth (5th percentile of the 6 h cells),
`_ds` measures recomputed on the thinned counts; cells below that depth are blank.
collaborator's measures, per panel: x = UMIs per 10,000 host UMIs; r = x / mean of x over the matched mock's cells (expt 3 mock for the
early collections, 6 h mock for 6 h); score = sum_g r / sum_g max over all cells of r; fraction = genes with >= 1 UMI / panel size.
  ~/Library/jupyterlab-desktop/jlab_server/bin/python3 -I -W ignore 04_per_cell.py | tee 04_per_cell.out.txt
"""
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
from scipy import stats

MS = "./"
SC = "./analysis/analysis-scrna-seq/"
v1 = pd.read_csv("rg61_membership_v1_6h_pseudobulk.csv", index_col=0); v2 = pd.read_csv("rg61_membership_v2_all_auc.csv", index_col=0)
P1, P2 = list(v1.index[v1.member]), list(v2.index[v2.member])
G = list(dict.fromkeys(P1 + P2))
print("panels: version 1 %d genes, version 2 %d, union %d" % (len(P1), len(P2), len(G)))

# expt 1: stream the gene x cell raw tables; keep panel rows + PV_genome, sum host rows per cell
frames = []
for name, keep in (("PV-UnaG_MOI1_hydantoin", None), ("mock_hydantoin", ("mock_hyd_a", "mock_hyd_c"))):
    path = SC + "expt1_per_cell_tables_20261025/expt1_full_raw_counts_%s.csv.gz" % name
    head = pd.read_csv(path, nrows=0).columns[1:]
    host = np.zeros(len(head)); rows = {}; ngenes = 0
    for ch in pd.read_csv(path, chunksize=3000, index_col=0):
        pv = ch.index == "PV_genome"; ngenes += (~pv).sum()
        host += ch.values[~pv].sum(axis=0)
        for g in ch.index.intersection(G + ["PV_genome"]):
            rows[g] = ch.loc[g].values
    assert ngenes == 18902 and set(rows) == set(G + ["PV_genome"]), (ngenes, set(G) - set(rows))
    lab = [c.split(" ") for c in head]
    d = pd.DataFrame({"sample": [l[0] for l in lab], "barcode": [l[1] for l in lab], "host_umis": host, "pv_umis": rows["PV_genome"]})
    for g in G:
        d[g] = rows[g]
    if keep:
        d = d[d["sample"].isin(keep)]
    frames.append(d)
e1 = pd.concat(frames, ignore_index=True)
e1["experiment"] = "expt 1"
e1["collection"] = np.where(e1["sample"].str.startswith("mock"), "6 h mock", "6 h")
e1["replicate"] = e1["sample"].str[-1]

# expt 3
pc = pd.read_csv(SC + "expt1_per_cell_tables_20261025/expt1_slim_gene_list.csv", nrows=0)   # (only to fail loudly if moved)
genes_pc = pd.read_csv(SC + "expt1_per_cell_tables_20261025/expt1_full_raw_counts_mock_hydantoin.csv.gz", usecols=[0]).iloc[:, 0]
genes_pc = [g for g in genes_pc if g != "PV_genome"]; assert len(genes_pc) == 18902
a = ad.read_h5ad(MS + "expt3.h5ad")
keep = pd.read_csv(SC + "qc_floor_option3_20261012/expt3_cells_floor500.csv").keep_floor500.values
S3 = {"mock_A": "Mock", "mock_B": "Mock", "60_0_A": "60", "60_0_B": "60", "60_30_medium_A": "60+30", "60_30_medium_B": "60+30",
      "60_60_medium_A": "60+60", "60_60_medium_B": "60+60"}
sid = a.obs["sample_id"].astype(str).values
m = keep & np.isin(sid, list(S3))
X = a.layers["counts"][m]; X = X.tocsc() if sp.issparse(X) else sp.csc_matrix(X)
vi = pd.Index(a.var_names)
assert all(g in vi for g in genes_pc + G + ["PV_genome"])
host3 = np.asarray(X[:, vi.get_indexer(genes_pc)].sum(axis=1)).ravel()
e3 = pd.DataFrame({"sample": sid[m], "barcode": a.obs_names[m].values, "host_umis": host3,
                   "pv_umis": np.asarray(X[:, vi.get_loc("PV_genome")].todense()).ravel()})
sub = np.asarray(X[:, vi.get_indexer(G)].todense())
for j, g in enumerate(G):
    e3[g] = sub[:, j]
e3["experiment"] = "expt 3"; e3["collection"] = e3["sample"].map(S3); e3["replicate"] = e3["sample"].str[-1]
allmol = np.asarray(a.layers["counts"][m].sum(axis=1)).ravel()
print("expt 3: host UMIs (protein-coding) are a median %.1f%% of all molecules" % (100 * np.median(host3 / allmol)))

D = pd.concat([e3, e1], ignore_index=True)
ORDER = ["Mock", "60", "60+30", "60+60", "6 h mock", "6 h"]
D["collection"] = pd.Categorical(D.collection, ORDER, ordered=True)
D = D.sort_values(["collection", "replicate"], kind="stable").reset_index(drop=True)
D[G + ["host_umis", "pv_umis"]] = D[G + ["host_umis", "pv_umis"]].astype(np.int64)
n = D.collection.value_counts().reindex(ORDER)
print("cells:", dict(n)); assert list(n) == [2932, 2909, 2633, 3485, 2444, 3408], list(n)
assert dict(D[D.collection == "6 h"].replicate.value_counts()) == {"B": 1270, "C": 1140, "A": 998}
D["pv_share_pct"] = 100 * D.pv_umis / (D.host_umis + D.pv_umis)
REF = {"Mock": "Mock", "60": "Mock", "60+30": "Mock", "60+60": "Mock", "6 h mock": "6 h mock", "6 h": "6 h mock"}

def measures(df, panel, host):
    x = df[panel].values / host[:, None] * 1e4
    ref = df.collection.map(REF).values
    mm = {r: x[ref == r].mean(axis=0) if False else x[df.collection.values == r].mean(axis=0) for r in ("Mock", "6 h mock")}
    for r in mm:
        assert (mm[r] > 0).all(), [g for g, v in zip(panel, mm[r]) if v == 0]
    rr = x / np.vstack([mm[r] for r in ref])
    score = rr.sum(axis=1) / rr.max(axis=0).sum()
    frac = (df[panel].values >= 1).sum(axis=1) / len(panel)
    return score, frac

for v, Pn in (("v1", P1), ("v2", P2)):
    D["score_" + v], D["fraction_" + v] = measures(D, Pn, D.host_umis.values.astype(float))
    D["genes_detected_" + v] = (D[Pn].values >= 1).sum(axis=1)

def pspear(y, x, z):
    ry, rx, rz = (stats.rankdata(t) for t in (y, x, z))
    r = np.corrcoef([ry, rx, rz]); a_, b_, c_ = r[0, 1], r[0, 2], r[1, 2]
    return (a_ - b_ * c_) / np.sqrt((1 - b_ ** 2) * (1 - c_ ** 2))

CRAIG = {"score": [0.050, 0.016, 0.037, 0.005, None, 0.044], "fraction": [0.117, 0.416, 0.497, 0.455, None, 0.336]}
rng = np.random.default_rng(20261201)
D0 = D[D.collection != "6 h mock"]
DEPTH = int(np.percentile(D.host_umis[D.collection == "6 h"], 5))      #: the 5th percentile of the 6 h cells, the shallowest
print("down-sampling depth: %d host UMIs (5th percentile of the 6 h cells; one draw, seed 20261201); cells kept per collection:" % DEPTH,
      dict(D[D.host_umis >= DEPTH].collection.value_counts().reindex(ORDER)))
Dd = D[D.host_umis >= DEPTH].copy(); pkeep = DEPTH / Dd.host_umis.values
for g in G + ["pv_umis"]:
    Dd[g] = rng.binomial(Dd[g].values, pkeep)
res = []
for v, Pn in (("v1", P1), ("v2", P2)):
    sd, fd = measures(Dd, Pn, np.full(len(Dd), float(DEPTH)))
    Dd["score_ds_" + v], Dd["fraction_ds_" + v] = sd, fd
    for i, c in enumerate(ORDER):
        s = D[D.collection == c]; t = Dd[Dd.collection == c]
        for meas in ("score", "fraction"):
            y = s["%s_%s" % (meas, v)].values
            res.append(dict(version=v, collection=c, measure=meas, cells=len(s),
                            rho=stats.spearmanr(y, s.pv_umis).statistic,
                            craig=CRAIG[meas][i] if v == "v1" else None,
                            rho_vs_host_umis=stats.spearmanr(y, s.host_umis).statistic,
                            partial_rho_host_controlled=pspear(y, s.pv_umis.values, s.host_umis.values),
                            cells_downsampled=len(t),
                            rho_downsampled=stats.spearmanr(t["%s_ds_%s" % (meas, v)], t.pv_umis).statistic))
R = pd.DataFrame(res)
ctx = pd.DataFrame([dict(collection=c, cells=int((D.collection == c).sum()), median_host_umis=D.host_umis[D.collection == c].median(),
                         median_pv_umis=D.pv_umis[D.collection == c].median(), median_pv_share_pct=D.pv_share_pct[D.collection == c].median(),
                         rho_pv_vs_host_umis=stats.spearmanr(D.pv_umis[D.collection == c], D.host_umis[D.collection == c]).statistic)
                    for c in ORDER])
print("\nper collection:\n" + ctx.round(3).to_string(index=False))
print("\nrho vs PV UMIs (replicates pooled, zeros kept); Craig's values for version 1:")
print(R.round(3).to_string(index=False))
for v in ("v1", "v2"):
    for m_ in ("score", "fraction"):
        D.loc[Dd.index, "%s_ds_%s" % (m_, v)] = Dd["%s_ds_%s" % (m_, v)]
D.loc[Dd.index, "pv_umis_ds"] = Dd.pv_umis
D["host_umis_ds"] = np.where(D.index.isin(Dd.index), DEPTH, np.nan)
R.to_csv("rg61_rho_vs_pv.csv", index=False, float_format="%.4f"); ctx.to_csv("rg61_collection_depth_context.csv", index=False, float_format="%.4f")
cols = ["experiment", "collection", "sample", "replicate", "barcode", "host_umis", "pv_umis", "pv_share_pct",
        "genes_detected_v1", "fraction_v1", "score_v1", "genes_detected_v2", "fraction_v2", "score_v2",
        "host_umis_ds", "pv_umis_ds", "fraction_ds_v1", "score_ds_v1", "fraction_ds_v2", "score_ds_v2"] + G
D[cols].to_csv("rg61_per_cell_fig_x.csv.gz", index=False, float_format="%.6g")
print("\nwrote rg61_per_cell_fig_x.csv.gz (%d cells x %d columns), rg61_rho_vs_pv.csv, rg61_collection_depth_context.csv" % (len(D), len(cols)))
