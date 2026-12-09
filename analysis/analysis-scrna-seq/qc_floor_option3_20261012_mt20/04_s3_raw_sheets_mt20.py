#!/usr/bin/env python3
""": Fig S3's two raw sheets at < 20% mtRNA. 2026-12-06.
`current/Figure S3/data curated for craig/Figure S3 data.xlsx` computes every plotted value by formula from two raw sheets:
'raw - cells per sample' (cells analysed per sample) and 'raw - per-sample sums' (for each of the 18,902 protein-coding genes and
each of the 12 samples: sum, minimum and maximum of ln(1 + UMIs / total UMIs x 10,000) over the sample's analysed cells).
Pasting the 20% versions of these two sheets into a copy of the workbook recomputes the 'AUC, all genes', 'A plotted' and
'B plotted' sheets. 'C, D plotted' points at rows of the 10% gene set, and 'E plotted' holds Fig 4's 10% values; both need
re-selecting (see the README).
  check10/ expt3.h5ad, floor500 cells: must equal the workbook's two raw sheets (counts exactly; sums to float32 precision)
  mt20/ expt3_mt20.h5ad (17,718 cells). Check: the workbook's own set formula, applied to these sums, gives the 20% rule's
            gene list (auc_rule_genes_floor500_mt20.csv) gene for gene and direction for direction; at 10% it gives the 10% list
  ~/Library/jupyterlab-desktop/jlab_server/bin/python3 -I 04_s3_raw_sheets_mt20.py | tee 04_s3_raw_sheets_mt20.out.txt
"""
import hashlib, os, numpy as np, pandas as pd, anndata as ad, openpyxl

HERE = os.path.dirname(os.path.abspath(__file__))
MS = "./"
WB = MS + "current/Figure S3/data curated for craig/Figure S3 data.xlsx"
Q10 = os.path.join(HERE, "..", "qc_floor_option3_20261012") + "/"
MD5 = {WB: "96d9ee7b67df4a9dc6e8980c22fdda5e", MS + "expt3.h5ad": "605787bc44a23b830239043d9f8b4598",
       Q10 + "expt3_cells_floor500.csv": "2681807742a898b1408ce301639745d6", Q10 + "auc_rule_genes_floor500.csv": "0565f040c4046edc718d8d694a986a16",
       os.path.join(HERE, "expt3_mt20.h5ad"): "a0a416ded8ef64e865ba2c971939443e",
       os.path.join(HERE, "auc_rule_genes_floor500_mt20.csv"): "755949166ae888dd4e754bd31cce5e27"}
for p, h in MD5.items():
    assert hashlib.md5(open(p, "rb").read()).hexdigest() == h, "input changed on disk: " + p
LAB = {"Mock": "mock", "30 min": "30_0", "60 min": "60_0", "90 min": "60_30_GuHCl", "60 + 30 min": "60_30_medium", "60 + 60 min": "60_60_medium"}

wb = openpyxl.load_workbook(WB, read_only=True, data_only=False)
C = pd.DataFrame(list(wb["raw - cells per sample"].iter_rows(values_only=True))[1:], columns=["sample", "condition", "cells analyzed"])
rows = list(wb["raw - per-sample sums"].iter_rows(values_only=True))
HEAD = list(rows[0]); S = pd.DataFrame(rows[1:], columns=HEAD).set_index(HEAD[0])
SAMPLES = list(C["sample"]); assert [h.split(":")[0] for h in HEAD[1::3]] == SAMPLES and len(S) == 18902
SID = {s: LAB[s.rsplit(" ", 1)[0]] + "_" + s.rsplit(" ", 1)[1].upper() for s in SAMPLES}   # "60 + 30 min a" -> 60_30_medium_A
GENES = list(S.index)


def sheets(h5ad, keep):
    a = ad.read_h5ad(h5ad)
    keep = np.ones(a.n_obs, bool) if keep is None else keep
    gi = pd.Index(a.var_names).get_indexer(GENES); assert (gi >= 0).all()
    sid = a.obs["sample_id"].astype(str).values
    cells, out = [], {}
    for s in SAMPLES:
        m = keep & (sid == SID[s]); X = a.layers["lognorm"][m][:, gi]
        X = np.asarray(X.toarray() if hasattr(X, "toarray") else X, dtype=np.float64)
        cells.append(int(m.sum()))
        out[HEAD[1 + 3 * SAMPLES.index(s)]] = X.sum(0)
        out[HEAD[2 + 3 * SAMPLES.index(s)]] = X.min(0)
        out[HEAD[3 + 3 * SAMPLES.index(s)]] = X.max(0)
    c = C.copy(); c["cells analyzed"] = cells
    return c, pd.DataFrame(out, index=pd.Index(GENES, name=HEAD[0]))[HEAD[1:]]


def rule_set(cells, sums):   # the workbook's 'AUC, all genes' formulas: AUC, per 1,000, log2 FC vs mock, eligible, set
    conds = list(LAB); auc, per = {}, {}
    for k in conds:
        sa, sb = k + " a", k + " b"
        f = lambda s, w: sums[s + ": " + w + " of ln(1 + UMIs / total UMIs × 10,000) over its analyzed cells"]
        auc[k] = f(sa, "sum") + f(sb, "sum") - (np.minimum(f(sa, "minimum"), f(sb, "minimum")) + np.maximum(f(sa, "maximum"), f(sb, "maximum"))) / 2
        n = cells.set_index("sample")["cells analyzed"]
        per[k] = auc[k] / (n[sa] + n[sb]) * 1000
    auc, per = pd.DataFrame(auc), pd.DataFrame(per)
    lfc = pd.DataFrame({k: np.log2((per[k] + 1) / (per["Mock"] + 1)) for k in conds[1:]})
    elig = auc.max(1) >= 100
    up, dn = lfc.max(1) >= 1, lfc.min(1) <= -1
    return pd.Series(np.where(elig & up & dn, "both", np.where(elig & up, "up", np.where(elig & dn, "down", ""))), index=auc.index)


def compare_rule(st, ref_csv, label):
    R = pd.read_csv(ref_csv).set_index("gene")["direction"]
    got = st[st != ""]
    assert set(got.index) == set(R.index) and (got.loc[R.index] == R).all(), (label, sorted(set(got.index) ^ set(R.index)))
    print("check: the workbook's set formula on the %s sums gives the %s rule list exactly: %s" % (label, label, dict(got.value_counts())))


os.makedirs(os.path.join(HERE, "check10"), exist_ok=True); os.makedirs(os.path.join(HERE, "mt20"), exist_ok=True)
F = pd.read_csv(Q10 + "expt3_cells_floor500.csv")
c10, s10 = sheets(MS + "expt3.h5ad", F.keep_floor500.values)
assert (c10.values == C.values).all(), "cells per sample differ"
ref = S.astype(float); d = np.abs(s10.values - ref.values); rel = d / np.maximum(np.abs(ref.values), 1)
assert rel.max() < 1e-5, rel.max()
print("check10: cells per sample equal the workbook's; per-sample sums, minima and maxima equal it to %.1e (relative; float32 lognorm), %d genes x 36 columns"
      % (rel.max(), len(GENES)))
compare_rule(rule_set(c10, s10), Q10 + "auc_rule_genes_floor500.csv", "10%")
c10.to_csv(os.path.join(HERE, "check10", "s3_raw_cells_per_sample.csv"), index=False)
s10.to_csv(os.path.join(HERE, "check10", "s3_raw_per_sample_sums.csv"), float_format="%.9g")

c20, s20 = sheets(os.path.join(HERE, "expt3_mt20.h5ad"), None)
print("20%: cells per sample", dict(zip(c20["sample"], c20["cells analyzed"])), "total", c20["cells analyzed"].sum())
assert c20["cells analyzed"].sum() == 17718
st20 = rule_set(c20, s20)
compare_rule(st20, os.path.join(HERE, "auc_rule_genes_floor500_mt20.csv"), "20%")
for name, df in (("s3_raw_cells_per_sample_mt20.csv", c20), ("s3_raw_per_sample_sums_mt20.csv", s20)):
    p = os.path.join(HERE, "mt20", name)
    if name.startswith("s3_raw_cells"):
        df.to_csv(p, index=False)
    else:
        df.to_csv(p, float_format="%.9g")
    print("wrote mt20/%s (%d bytes)" % (name, os.path.getsize(p)))
