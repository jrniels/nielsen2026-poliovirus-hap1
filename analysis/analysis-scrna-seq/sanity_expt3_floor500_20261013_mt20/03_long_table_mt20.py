#!/usr/bin/env python3
""", Sanity at < 20% mt, step 3: the long table for Fig 4's models. 2026-12-06.
As../sanity_expt3_floor500_20261013/03_long_table.py (barcodes from each column's original h5 index; PV scale = cell-weighted
mean Sanity PV_genome, infected samples minus mock), with two changes: the cells are the 17,718 at < 20% mt, and the genes
are the induced set (up + both) of../qc_floor_option3_20261012_mt20/auc_rule_genes_floor500_mt20.csv, the list the rule
gives at 20%: 142 genes, ST8SIA5 in and CLK1 out against the 10% list.
Check: build on the 10% run's Sanity output, cells and list reproduces its sanity_long_142.csv.gz and pv_scale.csv.
Then gzips this run's Sanity outputs, as the 10% run did.

  ~/Library/jupyterlab-desktop/jlab_server/bin/python3 -I 03_long_table_mt20.py | tee 03_long_table_mt20.out.txt
"""
import glob, gzip, hashlib, os, shutil, numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
TEN = os.path.join(HERE, "../sanity_expt3_floor500_20261013/")
LIST20 = os.path.join(HERE, "../qc_floor_option3_20261012_mt20/auc_rule_genes_floor500_mt20.csv")
MD5 = {TEN + "sanity_long_142.csv.gz": "15caab2b046c1f3565affa615de5ed83", TEN + "pv_scale.csv": "1663cdc7dcd2c47363b7926bc816a062",
       os.path.join(HERE, "../r257_fig3_contrast_p_20261012/r257_p_143.csv"): "f8ec803c75575da7a2551a657efd431e"}
TT = {"30_0": 30, "60_0": 60, "60_30_guhcl": 90, "60_30_medium": 90, "60_60_medium": 120, "mock": 120}


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


for p, h in MD5.items():
    assert md5(p) == h, "input changed on disk: " + p


def build(sanity_dir, Q, keepcol, G):
    parts, pv_rows = [], []
    for d in sorted(glob.glob(sanity_dir + "*/")):
        s = os.path.basename(d.rstrip("/")); sid = s.replace("guhcl", "GuHCl")[:-1] + s[-1].upper()
        f = d + "log_transcription_quotients.txt"; f = f if os.path.exists(f) else f + ".gz"
        L = pd.read_csv(f, sep="\t", index_col=0); L = L[~L.index.duplicated(keep="first")]
        q = Q[Q.sample_id == sid].reset_index(drop=True)
        idx = L.columns.astype(int).to_numpy(); assert q[keepcol].values[idx].all() and len(idx) == q[keepcol].sum()
        bc = q.barcode.values[idx]
        pv = L.loc["PV_genome"].to_numpy(); sub = L.loc[G].T; sub.index = range(len(bc))
        long = sub.reset_index().rename(columns={"index": "cell"}).melt(id_vars="cell", var_name="gene", value_name="expression")
        long["barcode"] = bc[long.cell.to_numpy()]; long["PV_genome"] = pv[long.cell.to_numpy()]; long["sample"] = s
        trt = s.rsplit("_", 1)[0]; long["treatment"], long["total_time"] = trt, TT[trt]
        long["change_media"] = trt in ("60_30_medium", "60_60_medium")
        parts.append(long); pv_rows.append({"sample": s, "cells": len(bc), "PV_mean": pv.mean()})
    LT = pd.concat(parts, ignore_index=True); P = pd.DataFrame(pv_rows); mock = P["sample"].str.startswith("mock")
    sm = (P.PV_mean * P.cells)[~mock].sum() / P.cells[~mock].sum(); mm = (P.PV_mean * P.cells)[mock].sum() / P.cells[mock].sum()
    return LT, P, pd.DataFrame({"samp_mean_PV": [sm], "mock_mean_PV": [mm]})


# check on the 10% run
Q10 = pd.read_csv(TEN + "cells_floor500.csv.gz")
G10 = [g for g in pd.read_csv(os.path.join(HERE, "../r257_fig3_contrast_p_20261012/r257_p_143.csv")).gene if g != "LAMA3"]
assert len(G10) == 142
LT10, P10, S10 = build(TEN + "sanity_out/", Q10, "keep", G10)
ref = pd.read_csv(TEN + "sanity_long_142.csv.gz")
assert list(ref.columns) == list(LT10.columns) and len(ref) == len(LT10)
for c in ref.columns:
    if ref[c].dtype.kind == "f":
        assert np.allclose(ref[c].values, LT10[c].values, rtol=1e-12, atol=0), c
    else:
        assert (ref[c].astype(str).values == LT10[c].astype(str).values).all(), c
sref = pd.read_csv(TEN + "pv_scale.csv")
assert np.allclose(sref.values, S10.values, rtol=1e-12)
print("check: build() on the 10%% run reproduces sanity_long_142.csv.gz (%d rows, every column) and pv_scale.csv" % len(ref))
del LT10, ref

# the 20% run
L20 = pd.read_csv(LIST20)
G = sorted(L20.gene[L20.direction.isin(["up", "both"])])
assert len(G) == 142 and "ST8SIA5" in G and "CLK1" not in G
print("genes: %d (vs the 10%% list: +%s -%s)" % (len(G), ",".join(sorted(set(G) - set(G10))), ",".join(sorted(set(G10) - set(G)))))
Q = pd.read_csv(os.path.join(HERE, "cells_mt20.csv.gz"))
LT, P, S = build(os.path.join(HERE, "sanity_out/"), Q, "keep20", G)
for _, r in P.iterrows():
    print("%-15s cells %5d" % (r["sample"], r.cells))
print("cells %d | PV scale %.4f - %.4f = %.4f (10%%: %.4f)" % (P.cells.sum(), S.samp_mean_PV[0], S.mock_mean_PV[0],
      S.samp_mean_PV[0] - S.mock_mean_PV[0], S10.samp_mean_PV[0] - S10.mock_mean_PV[0]))
assert P.cells.sum() == 17718
LT.to_csv(os.path.join(HERE, "sanity_long_142_mt20.csv.gz"), index=False)
S.to_csv(os.path.join(HERE, "pv_scale_mt20.csv"), index=False)
print("wrote sanity_long_142_mt20.csv.gz, pv_scale_mt20.csv")
for d in sorted(glob.glob(os.path.join(HERE, "sanity_out/*/"))):
    for n in ("log_transcription_quotients.txt", "ltq_error_bars.txt"):
        p = d + n
        if os.path.exists(p):
            with open(p, "rb") as a, gzip.open(p + ".gz", "wb") as b:
                shutil.copyfileobj(a, b)
            with open(p, "rb") as a, gzip.open(p + ".gz", "rb") as b:
                assert hashlib.md5(a.read()).digest() == hashlib.md5(b.read()).digest(), p
            os.remove(p)
print("Sanity outputs gzipped (each checked against its original before removal)")
