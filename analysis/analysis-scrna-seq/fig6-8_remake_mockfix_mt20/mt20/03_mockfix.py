#!/usr/bin/env python3
"""Re-reference the 6 h comparisons to the matched Expt1 mock + hydantoin (mock_hyd_a, mock_hyd_c; mock_hyd_b, 81 cells,
excluded) - author 2026-11-10. Same Welch test, same testability rules, same two families; only the 6 h-vs-mock contrasts change:
  target (Fig 6): 60/mock, 60+60/mock, 6h_s1/E1mock (was 6h_s1/mock)
  catalog (Figs 7-8): 60/mock, 60+30/mock, 60+60/mock, 6h_s1/E1mock, 6h_s2/E1mock, 6h_s2/6h_s1
"mock" = Expt3 mock. Outputs tidy CSVs for the figure scripts and a change report against collaborator's (rebuilt) results."""
import importlib.util, csv, json, numpy as np, openpyxl, collections, warnings
warnings.filterwarnings("ignore")
import os
INP = next(p for p in ("../inputs", "../fig678/inputs") if os.path.isdir(p))   # device layout, then workspace layout
spec = importlib.util.spec_from_file_location("r", "02_reproduce_tests.py"); r = importlib.util.module_from_spec(spec); spec.loader.exec_module(r)
wb = openpyxl.load_workbook(os.path.join(INP, "Figure 6-8 source data.xlsx"), read_only=True, data_only=True)
rows = list(wb["Late AB sensitivity"].iter_rows(values_only=True))
fam = collections.defaultdict(list)
for x in rows[5:]:
    if x[0]: fam[x[0]].append(x[1])
OLD = {"target": [("60", "mock"), ("60+60", "mock"), ("6h_s1", "mock")],
       "catalog": [("60", "mock"), ("60+30", "mock"), ("60+60", "mock"), ("6h_s1", "mock"), ("6h_s2", "mock"), ("6h_s2", "6h_s1")]}
NEW = {"target": [("60", "mock"), ("60+60", "mock"), ("6h_s1", "e1mock")],
       "catalog": [("60", "mock"), ("60+30", "mock"), ("60+60", "mock"), ("6h_s1", "e1mock"), ("6h_s2", "e1mock"), ("6h_s2", "6h_s1")]}
LBL = {("60", "mock"): "60", ("60+30", "mock"): "60+30", ("60+60", "mock"): "60+60", ("6h_s1", "mock"): "6 h",
       ("6h_s1", "e1mock"): "6 h", ("6h_s2", "mock"): "6 h stock 2", ("6h_s2", "e1mock"): "6 h stock 2", ("6h_s2", "6h_s1"): "stock 2 vs 1"}
out = {}
for f in ("target", "catalog"):
    ro, qo, ko = r.family(fam[f], OLD[f]); rn, qn, kn = r.family(fam[f], NEW[f])
    out[f] = (ro, qo, rn, qn); print(f, "finite tests old", len(ko), "new", len(kn))
# per-sample values for every family gene
S = ["mock_A", "mock_B", "60_0_A", "60_0_B", "60_30_medium_A", "60_30_medium_B", "60_60_medium_A", "60_60_medium_B",
     "PV-UnaG_hiMOI_Hyd_A", "PV-UnaG_hiMOI_Hyd_B", "PV-UnaG_hiMOI_Hyd_C", "mock_hyd_a", "mock_hyd_c"]
COND = {"mock_A": "Mock", "mock_B": "Mock", "60_0_A": "60", "60_0_B": "60", "60_30_medium_A": "60+30", "60_30_medium_B": "60+30",
        "60_60_medium_A": "60+60", "60_60_medium_B": "60+60", "PV-UnaG_hiMOI_Hyd_A": "6 h", "PV-UnaG_hiMOI_Hyd_B": "6 h",
        "PV-UnaG_hiMOI_Hyd_C": "6 h", "mock_hyd_a": "Mock (Expt 1)", "mock_hyd_c": "Mock (Expt 1)"}
EXP = {k: ("Expt1" if k.startswith(("PV-", "mock_hyd")) else "Expt3") for k in S}
allg = sorted(set(fam["target"]) | set(fam["catalog"]))
with open("per_sample_values.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["gene", "sample", "condition", "experiment", "raw_umis", "size_factor", "log2_norm_plus_0.5", "log2_relative_to_own_mock"])
    for g in allg:
        i = r.row(g)
        if i is None: continue
        v = {s: float(np.log2(r.C[i, r.si[s]] / r.SF[s] + 0.5)) for s in S}
        m3 = np.mean([v["mock_A"], v["mock_B"]]); m1 = np.mean([v["mock_hyd_a"], v["mock_hyd_c"]])
        for s in S:
            w.writerow([g, s, COND[s], EXP[s], int(r.C[i, r.si[s]]), f"{r.SF[s]:.6f}", f"{v[s]:.6f}", f"{v[s] - (m1 if EXP[s] == 'Expt1' else m3):.6f}"])
with open("tests_old_vs_new.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["family", "gene", "comparison", "control", "status_old", "p_old", "q_old", "status_new", "p_new", "q_new", "sig_old", "sig_new"])
    for f in ("target", "catalog"):
        ro, qo, rn, qn = out[f]
        for g in fam[f]:
            for co, cn in zip(OLD[f], NEW[f]):
                po, so = ro[(g, co)]; pn, sn = rn[(g, cn)]
                a, b = qo.get((g, co)), qn.get((g, cn))
                w.writerow([f, g, LBL[cn], {"mock": "Expt3 mock", "e1mock": "Expt1 mock", "6h_s1": "6 h stock 1"}[cn[1]], so,
                            "" if po is None else f"{po:.6g}", "" if a is None else f"{a:.6g}", sn, "" if pn is None else f"{pn:.6g}",
                            "" if b is None else f"{b:.6g}", int(a is not None and a < 0.05), int(b is not None and b < 0.05)])
print("wrote per_sample_values.csv, tests_old_vs_new.csv")
