#!/usr/bin/env python3
""": is the interferon / pattern-recognition axis induced in expt 3? scRNA-seq, the 17,476 analysed cells (>= 500-genes floor).
Per gene x condition (six conditions): AUC per 1,000 cells, log2 fold change vs mock on AUC per 1,000 (+1, as the selection rule), % of cells expressing,
raw AUC max, and membership of the selection rule (six conditions: the 142 induced / 43 reduced; four conditions: the 59 / 17).
Genes: PRR sensors and adaptors, IFN ligands, and the Hallmark IFN-alpha and IFN-gamma sets (ISGs); Hallmark TNF-alpha/NF-kB as the positive control.
  python3 rg14_ifn_prr.py | tee rg14_ifn_prr.out.txt -> rg14_gene_values.csv, rg14_set_summary.csv
"""
import re, numpy as np, pandas as pd, anndata as ad
from scipy.integrate import trapezoid
MS = "./"
ORDER = ["mock", "30/0", "60/0", "60/30 guhcl", "60/30 medium", "60/60 medium"]; INF = ORDER[1:]
NAME = {"mock": "mock", "30/0": "30", "60/0": "60", "60/30 guhcl": "90", "60/30 medium": "60+30", "60/60 medium": "60+60"}
a = ad.read_h5ad(MS + "expt3.h5ad")
F = pd.read_csv("../qc_floor_option3_20261012/expt3_cells_floor500.csv"); assert (F.obs_name.values == a.obs_names.values).all()
keep = F.keep_floor500.values; cond = a.obs["condition"].astype(str).values; V = list(a.var_names)
gmt = {l.split("\t")[0]: l.rstrip("\n").split("\t")[2:] for l in open(MS + "h.all.v2026.1.Hs.symbols.gmt.txt")}
SETS = {"Hallmark IFN-alpha response": gmt["HALLMARK_INTERFERON_ALPHA_RESPONSE"], "Hallmark IFN-gamma response": gmt["HALLMARK_INTERFERON_GAMMA_RESPONSE"],
        "Hallmark TNF-alpha/NF-kB (positive control)": gmt["HALLMARK_TNFA_SIGNALING_VIA_NFKB"]}
PRR = ["DDX58", "IFIH1", "DHX58", "MAVS", "CGAS", "TMEM173", "EIF2AK2", "TBK1", "IRF3", "IRF7", "NOD1", "NOD2"] + \
      sorted([g for g in V if re.fullmatch(r"TLR\d+", g)], key=lambda x: int(x[3:])) + sorted([g for g in V if re.fullmatch(r"NLRP\d+", g)], key=lambda x: int(x[4:]))
LIG = [g for g in ["IFNB1", "IFNL1", "IFNL2", "IFNL3", "IFNG", "IFNE", "IFNK", "IFNW1"] if g in V] + sorted(g for g in V if re.fullmatch(r"IFNA\d+", g))
CAT = {**{g: "PRR sensor/adaptor" for g in PRR}, **{g: "IFN ligand" for g in LIG}}
genes = list(dict.fromkeys(PRR + LIG + [g for s in SETS.values() for g in s if g in V]))
gi = [V.index(g) for g in genes]
X = a.layers["lognorm"][keep][:, gi]; X = np.asarray(X.toarray() if hasattr(X, "toarray") else X); c = cond[keep]
A, P, N = {}, {}, {}
for k in ORDER:
    m = np.sort(X[c == k], axis=0); N[k] = m.shape[0]; A[k] = trapezoid(m, np.arange(N[k]), axis=0); P[k] = 100 * (X[c == k] > 0).mean(axis=0)
A = pd.DataFrame(A, index=genes); PK = A.div(pd.Series(N)) * 1000; P = pd.DataFrame(P, index=genes)
LN = pd.DataFrame({k: np.log2((PK[k] + 1) / (PK["mock"] + 1)) for k in INF})
L6 = pd.read_csv("../qc_floor_option3_20261012/auc_rule_genes_floor500.csv").set_index("gene").direction
L4 = pd.read_csv("../rg4_doublets_minus_list_20261021/rg4_genes.csv").set_index("gene").floored
out = pd.DataFrame(index=genes)
out["category"] = [CAT.get(g, "") + ("; " if g in CAT and any(g in s for s in SETS.values()) else "") + "; ".join(n.split(" (")[0] for n, s in SETS.items() if g in s) for g in genes]
for k in ORDER: out["AUC_per_1000_" + NAME[k]] = PK[k].round(3)
for k in INF: out["log2FC_vs_mock_" + NAME[k]] = LN[k].round(3)
for k in ORDER: out["pct_cells_expressing_" + NAME[k]] = P[k].round(2)
out["raw_AUC_max"] = A.max(axis=1).round(1)
out["selected_six_conditions"] = [L6.get(g, "") for g in genes]; out["selected_four_conditions"] = [L4.get(g, "") if isinstance(L4.get(g, ""), str) else "" for g in genes]
out.index.name = "gene"; out.to_csv("rg14_gene_values.csv")
print("cells per condition:", N)
print("\nPRR sensors/adaptors and IFN ligands (raw AUC max; max log2FC vs mock; % expressing mock -> max infected; selected?):")
for g in PRR + LIG:
    print("  %-8s raw AUC max %7.1f | max log2FC %+5.2f | expressing %5.2f%% -> %5.2f%% | six %-4s four %s"
          % (g, out.loc[g, "raw_AUC_max"], LN.loc[g].max(), P.loc[g, "mock"], P.loc[g, INF].max(), out.loc[g, "selected_six_conditions"] or "-", out.loc[g, "selected_four_conditions"] or "-"))
rows = []
for n, s in SETS.items():
    g = [x for x in s if x in V]; det = [x for x in g if A.loc[x].max() >= 100]
    r = {"set": n, "genes_in_data": len(g), "detected_raw_AUC_max>=100": len(det),
         "selected_six_up": sum(L6.get(x, "") in ("up", "both") for x in g), "selected_six_down": sum(L6.get(x, "") in ("down", "both") for x in g)}
    for k in INF: r["median_log2FC_detected_" + NAME[k]] = round(float(LN.loc[det, k].median()), 3)
    rows.append(r)
S = pd.DataFrame(rows).set_index("set"); S.to_csv("rg14_set_summary.csv")
print("\nset summary (median log2FC over genes with raw AUC max >= 100):"); print(S.to_string())
for n, s in list(SETS.items())[:2]:
    up = [x for x in s if L6.get(x, "") in ("up", "both")]
    print("  %s genes in the 142: %s" % (n.split(" (")[0], ", ".join(sorted(up)) or "none"))
