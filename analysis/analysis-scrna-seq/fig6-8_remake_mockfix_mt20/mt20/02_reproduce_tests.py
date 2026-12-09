#!/usr/bin/env python3
"""GATE 2: reproduce collaborator's Welch tests and BH q values (target family: 3 contrasts; catalog family: 6 contrasts)
from the rebuilt pseudobulks, before any change. Families and his q values from 'Figure 6-8 source data.xlsx'."""
import json, numpy as np, openpyxl, collections
from scipy import stats
import os
INP = next(p for p in ("../inputs", "../fig678/inputs") if os.path.isdir(p))   # device layout, then workspace layout
D = np.load("pseudobulk.npz", allow_pickle=True); genes = list(D["genes"]); samp = list(D["samples"]); C = D["counts"].astype(float)
SF = json.load(open("size_factors.json"))["size_factors"]
gi = {g: i for i, g in enumerate(genes)}
ALIAS = {"ADSS2": "ADSS", "CDC50A": "TMEM30A", "RIGI": "DDX58", "STING1": "TMEM173", "CCN1": "CYR61", "CCN2": "CTGF", "MRTFA": "MKL1",
         "CERT1": "COL4A3BP", "TAFAZZIN": "TAZ", "ACP3": "ACPP", "ATP5MJ": "ATP5MPL", "ATP5MK": "ATP5MD"}
def row(g):
    if g in gi: return gi[g]
    if ALIAS.get(g) in gi: return gi[ALIAS[g]]
    return None
G = {"mock": ["mock_A", "mock_B"], "60": ["60_0_A", "60_0_B"], "60+30": ["60_30_medium_A", "60_30_medium_B"],
     "60+60": ["60_60_medium_A", "60_60_medium_B"], "6h_s1": [f"PV-UnaG_hiMOI_Hyd_{x}" for x in "ABC"],
     "6h_s2": [f"PV-WT_hiMOI_Hyd_{x}" for x in "ABC"], "e1mock": ["mock_hyd_a", "mock_hyd_c"]}
si = {s: i for i, s in enumerate(samp)}
def vals(r, grp):
    cols = [si[s] for s in G[grp]]; raw = C[r, cols]; return raw, np.log2(raw / np.array([SF[s] for s in G[grp]]) + 0.5)
def test(g, case, ctrl):
    r = row(g)
    if r is None: return None, "unavailable"
    rc, lc = vals(r, case); rk, lk = vals(r, ctrl)
    if rc.sum() + rk.sum() < 10: return None, "low count"
    if np.all(lc == lc[0]) and np.all(lk == lk[0]): return None, "no variance"
    p = stats.ttest_ind(lc, lk, equal_var=False).pvalue
    return (p if np.isfinite(p) else None), ("tested" if np.isfinite(p) else "non-finite")
def bh(ps):
    ps = np.asarray(ps); n = len(ps); o = np.argsort(ps); q = np.empty(n)
    q[o] = np.minimum.accumulate((ps[o] * n / np.arange(1, n + 1))[::-1])[::-1]; return np.minimum(q, 1)
def family(glist, contrasts):
    res = {}
    for g in glist:
        for c in contrasts: res[(g, c)] = test(g, *c)
    keys = [k for k, v in res.items() if v[0] is not None]
    q = dict(zip(keys, bh([res[k][0] for k in keys])))
    return res, q, keys
if __name__ == "__main__":
    wb = openpyxl.load_workbook(os.path.join(INP, "Figure 6-8 source data.xlsx"), read_only=True, data_only=True)
    rows = list(wb["Late AB sensitivity"].iter_rows(values_only=True)); h = rows[4]
    fam = collections.defaultdict(list); primq = {}
    for r in rows[5:]:
        if r[0]: fam[r[0]].append(r[1]); primq[(r[0], r[1])] = r[3]
    print({k: len(v) for k, v in fam.items()})
    missing = [g for g in set(fam["target"]) | set(fam["catalog"]) if row(g) is None]
    print("family genes not in the 18,902 (after aliases):", len(missing), sorted(missing)[:30])
    TGT = [("60", "mock"), ("60+60", "mock"), ("6h_s1", "mock")]
    CAT = [("60", "mock"), ("60+30", "mock"), ("60+60", "mock"), ("6h_s1", "mock"), ("6h_s2", "mock"), ("6h_s2", "6h_s1")]
    rt, qt, kt = family(fam["target"], TGT); rc_, qc, kc = family(fam["catalog"], CAT)
    print("finite tests: target", len(kt), "(co-author 534); catalog", len(kc), "(co-author 3,089)")
    # compare with collaborator's primary 6 h q (Late AB sheet) and his displayed q (F6/F7/F8 sheets)
    dev = []
    for (f, g), q0 in primq.items():
        if q0 is None: continue
        q1 = (qt if f == "target" else qc).get((g, ("6h_s1", "mock")))
        if q1 is not None: dev.append((abs(q1 - q0), f, g, q0, q1))
    dev.sort(reverse=True); print("6 h primary q: compared", len(dev), "max |diff|", dev[0][0] if dev else None, dev[:3])
    def sheetq(sh, qcols, fam_q):
        rows = list(wb[sh].iter_rows(values_only=True)); hi = next(i for i, r in enumerate(rows) if r and r[0] == "Gene"); h = rows[hi]
        out = []
        for r in rows[hi + 1:]:
            if not r[0]: continue
            for col, c in qcols:
                if col in h and isinstance(r[h.index(col)], (int, float)):
                    q1 = fam_q.get((r[0], c)); out.append((abs((q1 if q1 is not None else 9) - r[h.index(col)]), r[0], col, r[h.index(col)], q1))
        out.sort(reverse=True); return out
    for sh, fq in (("F7 lipid genes", qc), ("F8 response genes", qc)):
        o = sheetq(sh, [("60 catalog q", ("60", "mock")), ("60+60 catalog q", ("60+60", "mock")), ("6h stock 1 catalog q", ("6h_s1", "mock"))], fq)
        print(sh, "compared", len(o), "max |diff|", o[0][0], "worst:", o[:2])
    rows6 = list(wb["F6 RNA profiles"].iter_rows(values_only=True))[5:]
    cmap = {"60": ("60", "mock"), "60+60": ("60+60", "mock"), "6h_stock1": ("6h_s1", "mock")}
    o = sorted(((abs((qt.get((r[0], cmap[r[1]])) or 9) - r[9]), r[0], r[1], r[9], qt.get((r[0], cmap[r[1]]))) for r in rows6
               if r[0] and r[1] in cmap and isinstance(r[9], (int, float))), reverse=True)
    print("F6 target q compared", len(o), "max |diff|", o[0][0], o[:2])
