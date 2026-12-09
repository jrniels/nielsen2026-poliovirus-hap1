#!/usr/bin/env python3
""", Sanity at < 20% mt, step 1. 2026-12-06. The 20% alternate of
../sanity_expt3_floor500_20261013/01_write_counts.py: per sample, the count table of the cells passing < 70,000 UMIs,
>= 500 genes and < 20% mt, cut from the same full tables (../sanity_expt3_20261012/counts/, tab-separated, which the
macOS Sanity build needs). Column labels keep each cell's index in the Cell Ranger h5, as the 10% run does.
Checks: the same code with < 10% rewrites the 10% run's mock_b and 30_0_a tables byte for byte; each kept column's
sum equals the cell's UMI total from the h5; 17,718 cells in all, matching../qc_floor_option3_20261012_mt20/.

  ~/Library/jupyterlab-desktop/jlab_server/bin/python3 -I 01_write_counts_mt20.py | tee 01_write_counts_mt20.out.txt
"""
import hashlib, io, os, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ALLC = os.path.join(HERE, "../sanity_expt3_20261012/counts/")
TEN = os.path.join(HERE, "../sanity_expt3_floor500_20261013/counts/")
QCF = os.path.join(HERE, "../qc_floor_option3_20261012/cells_qc.csv.gz")
CELLS20 = os.path.join(HERE, "../qc_floor_option3_20261012_mt20/expt3_cells_mt20.csv")
MD5 = {"30_0_a": "a43211f666d0c836d77930b82f4c43a7", "30_0_b": "0d6c91c58c91c5cd8d35f61ac692b670",
       "60_0_a": "ee62b83ddfe9df4ffab5d201916b1391", "60_0_b": "7d88333a1d44e7c32542dbb6313aaa47",
       "60_30_guhcl_a": "341eee95c91098de52b38d079f14f3ea", "60_30_guhcl_b": "d771423372310d6ae3a37136deb11916",
       "60_30_medium_a": "701518b203c70101c5ab4ce03a3c32da", "60_30_medium_b": "b7cc4289529b1d30556c7e923850b6d5",
       "60_60_medium_a": "ba93a0b6f7ad7a0c36314cccdf92d0c5", "60_60_medium_b": "2b08a1d64bacd8d0984edbe3afc9eed4",
       "mock_a": "940f1f3de34e5093b9736d0aa4f94423", "mock_b": "046247fd8021c0d8977b1691a8542368"}
TEN_MD5 = {"mock_b": "0d4cbe4f0df98f5e6d10e3f905624c4f", "30_0_a": "43621aa324d06a4ef3c0b17980980c7f"}


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


assert md5(QCF) == "f8909c89d8d0eb78db93315ac1912017"
for s, h in MD5.items():
    assert md5(ALLC + s + ".txt") == h, s
Q = pd.read_csv(QCF)
Q["keep10"] = Q.paper_qc & Q.f_g500
Q["keep20"] = (Q.total < 70000) & (Q.pct_mt < 20) & (Q.f_g500)
C20 = pd.read_csv(CELLS20)
assert Q.keep20.sum() == len(C20) == 17718
assert set(Q.sample_id[Q.keep20] + "|" + Q.barcode[Q.keep20]) == set(C20.sample_id + "|" + C20.obs_name)
rows = []
for s, q in Q.groupby("sample_id", sort=False):
    q = q.reset_index(drop=True)
    b = s.replace("GuHCl", "guhcl")[:-1] + s[-1].lower()
    C = pd.read_csv(ALLC + b + ".txt", sep="\t", index_col=0)
    assert C.shape[1] == len(q) and list(C.columns) == [str(i) for i in range(len(q))]
    if b in TEN_MD5:  # the 10% cut, rebuilt in memory, must equal the 10% run's file byte for byte
        buf = io.StringIO()
        C.loc[:, q.keep10.values].to_csv(buf, sep="\t", index_label="GeneID")
        assert hashlib.md5(buf.getvalue().encode()).hexdigest() == TEN_MD5[b], b
        assert md5(TEN + b + ".txt") == TEN_MD5[b]
    K = C.loc[:, q.keep20.values]
    assert (K.sum(axis=0).values == q.total[q.keep20].values).all(), "column sums differ from the h5 totals: " + b
    out = os.path.join(HERE, "counts", b + ".txt")
    K.to_csv(out, sep="\t", index_label="GeneID")
    rows.append({"sample": b, "cells_cellranger": len(q), "kept_mt10": int(q.keep10.sum()), "kept_mt20": int(q.keep20.sum()),
                 "genes": K.shape[0], "md5": md5(out)})
    print(rows[-1])
M = pd.DataFrame(rows)
M.to_csv(os.path.join(HERE, "01_counts_manifest.csv"), index=False)
print("total kept %d (10%%: %d); the 10%% cut of mock_b and 30_0_a reproduced the 10%% run's tables byte for byte; "
      "every kept column sums to its h5 UMI total" % (M.kept_mt20.sum(), M.kept_mt10.sum()))
assert M.kept_mt20.sum() == 17718 and M.kept_mt10.sum() == 17476
Q[["sample_id", "barcode", "genes", "total", "pct_mt", "keep10", "keep20"]].to_csv(os.path.join(HERE, "cells_mt20.csv.gz"),
                                                                                  index=False)
