#!/usr/bin/env python3
""": the co-author's two per-cell workbooks at < 20% mtRNA. 2026-12-06.
Today's Fig 7 A (build_fig6.py) reads its Expt 3 cells (FOS, JUN, EGR1, IER2; mock and 60 min) from
../per_cell_tables_20261023/expt3_142genes_per_cell_normalized.xlsx. The workbook code is the co-author's phase1.py, unchanged:
one sheet per condition, genes as rows (alphabetical), one column per cell labelled "<sample_id> <barcode>", counts as integers,
lognorm rounded to 6 decimals, written with xlsxwriter. Table S1 has no 20% version, so the S1 checks become the checks below.
  check10/ expt3.h5ad, floor500 cells, the 10% list: every data sheet must equal the co-author's workbooks cell for cell
  mt20/ expt3_mt20.h5ad (17,718 cells), the 20% list. Column counts
            must equal the 20% QC counts, and the AUC per 1,000 recomputed from the written values must match
../qc_floor_option3_20261012_mt20/auc_floor500_per_condition_mt20.csv
  python3 -I 01_workbooks_mt20.py | tee 01_workbooks_mt20.out.txt
"""
import hashlib, os, shutil, tempfile, numpy as np, pandas as pd, anndata as ad
from scipy.integrate import trapezoid

HERE = os.path.dirname(os.path.abspath(__file__))
SC = os.path.join(HERE, "..") + "/"
MS = "./"
R12 = SC + "per_cell_tables_20261023/"
Q10, Q20 = SC + "qc_floor_option3_20261012/", SC + "qc_floor_option3_20261012_mt20/"
MD5 = {R12 + "phase1.py": "feb0dbf4de15dc768c31ad75792daf07", MS + "expt3.h5ad": "605787bc44a23b830239043d9f8b4598",
       Q10 + "expt3_cells_floor500.csv": "2681807742a898b1408ce301639745d6", Q10 + "auc_rule_genes_floor500.csv": "0565f040c4046edc718d8d694a986a16",
       Q20 + "expt3_mt20.h5ad": "a0a416ded8ef64e865ba2c971939443e", Q20 + "auc_rule_genes_floor500_mt20.csv": "755949166ae888dd4e754bd31cce5e27",
       Q20 + "auc_floor500_per_condition_mt20.csv": "e23e7cb401a950b67d213478f987083e",
       R12 + "expt3_142genes_per_cell_normalized.xlsx": "4873919c8456de8bf0f0f32382e76307",
       R12 + "expt3_142genes_per_cell_raw_counts.xlsx": "29a011fe70a3bf654d28c79e5cd50d43"}
for p, h in MD5.items():
    assert hashlib.md5(open(p, "rb").read()).hexdigest() == h, "input changed on disk: " + p
TMP = tempfile.mkdtemp()
SHEETS = [("mock", "mock"), ("30 min", "30/0"), ("60 min", "60/0"), ("90 min", "60/30 guhcl"), ("60+30 min", "60/30 medium"), ("60+60 min", "60/60 medium")]
OUTS = (("counts", "expt3_142genes_per_cell_raw_counts%s.xlsx", None), ("lognorm", "expt3_142genes_per_cell_normalized%s.xlsx", 6))


def build(h5ad, keep, glist, run, suffix, readme_rows):
    a = ad.read_h5ad(h5ad)
    keep = np.ones(a.n_obs, bool) if keep is None else keep
    G = pd.read_csv(glist); genes = sorted(G.gene[G.direction.isin(["up", "both"])]); assert len(genes) == 142
    gi = [list(a.var_names).index(g) for g in genes]
    cond = a.obs["condition"].astype(str).values; sid = a.obs["sample_id"].astype(str).values
    def dense(layer, mask):   # phase1.py's
        X = a.layers[layer][mask][:, gi]; return np.asarray(X.toarray() if hasattr(X, "toarray") else X)
    README = pd.DataFrame({"item": ["what", "genes", "cells", "columns", "source", "built"], "value": readme_rows})
    written = {}
    os.makedirs(os.path.join(HERE, run), exist_ok=True)
    for layer, out, fmt in OUTS:
        out = os.path.join(HERE, run, out % suffix)
        tmp = os.path.join(TMP, os.path.basename(out))   # built locally, then copied: in place, xlsxwriter's seeks timed out on the synced Desktop
        with pd.ExcelWriter(tmp, engine="xlsxwriter") as W:
            r = README.copy(); r.loc[len(r)] = ["values", "raw UMI counts (integers)" if layer == "counts" else "log1p of counts normalised to 10,000 per cell: the values the AUC is computed on"]
            r.to_excel(W, sheet_name="README", index=False)
            for sheet, c in SHEETS:
                m = keep & (cond == c); X = dense(layer, m)
                cols = [f"{s} {b}" for s, b in zip(sid[m], a.obs_names[m])]
                df = pd.DataFrame(X.T, index=genes, columns=cols)
                df = df.astype(int) if layer == "counts" else df.astype(float).round(fmt)
                df.index.name = "gene"; df.to_excel(W, sheet_name=sheet)
                written[(layer, sheet)] = df
        shutil.copyfile(tmp, out)
        assert os.path.getsize(out) == os.path.getsize(tmp) and hashlib.md5(open(out, "rb").read()).digest() == hashlib.md5(open(tmp, "rb").read()).digest()
        os.remove(tmp)
        print("wrote %s/%s (%d bytes)" % (run, os.path.basename(out), os.path.getsize(out)))
    return written, genes


# check at 10%: the co-author's README rows verbatim, so only the data sheets are compared (the README sheet is the same text)
F = pd.read_csv(Q10 + "expt3_cells_floor500.csv")
R10 = ["Per-cell expression, scRNA-seq expt 3; genes as rows, one column per cell, one sheet per condition",
       "the 142 genes selected by the AUC rule on the >= 500-genes floor (141 induced + TTLL9, both directions)",
       "the 17,476 analysed cells (passing QC and >= 500 genes detected); mock 2,932 · 30 min 2,727 · 60 min 2,909 · 90 min 2,790 · 60+30 min 2,633 · 60+60 min 3,485",
       "<sample_id> <barcode>; sample ids give condition and replicate (A/B)",
       "expt3.h5ad (layers 'counts' and 'lognorm'); the earlier run, phase1.py", "2026-10-23"]
W10, _ = build(MS + "expt3.h5ad", F.keep_floor500.values, Q10 + "auc_rule_genes_floor500.csv", "check10", "", R10)
for layer, out, _f in OUTS:
    ref = pd.read_excel(R12 + out % "", sheet_name=None, index_col=0)
    new = pd.read_excel(os.path.join(HERE, "check10", out % ""), sheet_name=None, index_col=0)
    assert list(ref) == list(new)
    nd = 0
    for sheet, _c in SHEETS:
        x, y = ref[sheet], new[sheet]
        assert list(x.index) == list(y.index) and list(x.columns) == list(y.columns), (out, sheet, "labels")
        if layer == "counts":
            assert x.equals(y), (out, sheet)
        else:   # the 6-decimal values agree; a few differ in the last binary digit (float repr of the rounded value)
            dd = np.abs(x.values - y.values); assert dd.max() < 1e-15, (out, sheet, dd.max()); nd += int((dd > 0).sum())
    assert ref["README"].equals(new["README"]), (out, "README")
    print("check: check10/%s equals the reference's in every sheet (%s): labels and %s" % (out % "", ", ".join(new),
          "every value exactly" if layer == "counts" else "every value to < 1e-15 (%d of 2.48 M differ by 1-2 units in the last binary digit)" % nd))

# 20%
qc = pd.read_csv(Q20 + "qc_counts_mt20.csv")
n20 = qc[qc.level == "condition"].set_index("condition")["floor500_mt20"] if "level" in qc else None
R20 = ["Per-cell expression, scRNA-seq expt 3, mtRNA threshold < 20% (alternate; the analysis uses < 10%); genes as rows, one column per cell, one sheet per condition",
       "the 142 genes the AUC rule selects at < 20% mt on the >= 500-genes floor (induced, up or both); against the < 10% list ST8SIA5 is in and CLK1 out",
       "the 17,718 cells passing QC at < 20% mt and >= 500 genes detected; mock 2,969 · 30 min 2,762 · 60 min 2,937 · 90 min 2,845 · 60+30 min 2,668 · 60+60 min 3,537",
       "<sample_id> <barcode>; sample ids give condition and replicate (A/B)",
       "expt3_mt20.h5ad (layers 'counts' and 'lognorm'); the earlier run, 01_workbooks_mt20.py (the reference's phase1.py)", "2026-12-06"]
W20, genes = build(Q20 + "expt3_mt20.h5ad", None, Q20 + "auc_rule_genes_floor500_mt20.csv", "mt20", "_mt20", R20)
A = pd.read_csv(Q20 + "auc_floor500_per_condition_mt20.csv").set_index("gene")
expect = {"mock": 2969, "30/0": 2762, "60/0": 2937, "60/30 guhcl": 2845, "60/30 medium": 2668, "60/60 medium": 3537}
for sheet, c in SHEETS:
    X = W20[("lognorm", sheet)].values.T            # cells x genes, as written (6 decimals)
    assert X.shape[0] == expect[c] == int(A["n_cells_" + c].iloc[0]), (sheet, X.shape)
    if n20 is not None and c in n20.index:
        assert int(n20[c]) == expect[c], (c, n20[c])
    auc = trapezoid(np.sort(X, axis=0), np.arange(X.shape[0]), axis=0) / X.shape[0] * 1000
    d = np.abs(pd.Series(auc, index=genes) - A.loc[genes, "AUCper1000_" + c])
    assert d.max() < 2e-3, (sheet, d.max())
    print("%-10s %d cells (20%% QC count %d) | AUC per 1,000 from the written values vs the 20%% table, 142 genes: max |diff| %.1e"
          % (sheet, X.shape[0], expect[c], d.max()))
