#!/usr/bin/env python3
""": Fig 3 p-values that test their own plotted coefficient, BH per effect across the 143.

Sources (read only):
  drawn = fig 03 data/jrn142 heatmap - {fixed effects,pvalues}.csv (the run behind them is not on disk)
  run0430 = collaborator-pipeline/analysis/processed_chunks_genes_complete_data_expt3_2025-04-30.csv
The 143 = the 142 + ADAM32 (supp 01 auc_floor_per_cell.out.txt: fold change per 1,000 cells, raw floor, all protein-coding genes).
"""
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests
F3 = "./data/inputs/mixed effects/data/"
B = pd.read_csv("./pv_single_cell-main/analysis/"
                "processed_chunks_genes_complete_data_expt3_2025-04-30.csv").set_index("gene")
C = pd.read_csv(F3 + "jrn142 heatmap - fixed effects.csv").set_index("gene")
P = pd.read_csv(F3 + "jrn142 heatmap - pvalues.csv").set_index("gene")
G143 = sorted(set(C.index) | {"ADAM32"}); assert len(G143) == 143
b = B.loc[G143]; assert b.notna().all().all()
bh = lambda p: multipletests(p, method="fdr_bh")[1]
COLS = {"mock": "P_val_treat", "PV expression": "P_val_PVgen", "time": "P_val_time",
        "change media": "P_val_change_media", "time * media": "P_val_time_x_change_media"}

print("ADAM32, 04-30 run: coef Infection %.3f (=-fixedeff_treatment_mock); P_val_mock %.3g; P_val_treat %.3g"
      % (-b.loc["ADAM32", "fixedeff_treatment_mock"], b.loc["ADAM32", "P_val_mock"], b.loc["ADAM32", "P_val_treat"]))

# Infection: the contrast's own test (P_val_mock: t-test on the 30-min-track vs mock coefficient)
print("\nInfection, BH < 0.05 across the 143:")
inf = pd.DataFrame({"P_val_mock_0430": b.P_val_mock, "BH143_mock_0430": bh(b.P_val_mock),
                    "P_val_treat_0430": b.P_val_treat, "BH143_treat_0430": bh(b.P_val_treat)}, index=G143)
print("  contrast test (P_val_mock, 04-30 run):  %d of 143" % (inf.BH143_mock_0430 < 0.05).sum())
print("  omnibus F as drawn (P_val_treat, 04-30): %d of 143" % (inf.BH143_treat_0430 < 0.05).sum())
s142 = [g for g in G143 if g != "ADAM32"]
print("  on the 142 only, BH over 142, contrast test: %d" % (bh(b.loc[s142, "P_val_mock"]) < 0.05).sum())
for g in ("FOS", "EGR1", "IER2", "ADAM32"):
    print("  %-6s P_val_mock %.3g -> BH %.3g" % (g, inf.loc[g, "P_val_mock_0430"], inf.loc[g, "BH143_mock_0430"]))

# the other four: afex tests = the plotted coefficient's test for PV, change media, time x media (02_*.R); not for time
print("\nOther columns, BH < 0.05 across the 143 (afex p; 142 drawn + ADAM32 from 04-30 | all from 04-30):")
out = inf.copy()
for k, col in COLS.items():
    if k == "mock":
        continue
    mixed = pd.concat([P[k], pd.Series({"ADAM32": b.loc["ADAM32", col]})]).loc[G143]
    out["p_" + k] = mixed; out["BH143_" + k] = bh(mixed)
    print("  %-13s %3d | %3d%s" % (k, (bh(mixed) < 0.05).sum(), (bh(b[col]) < 0.05).sum(),
          "   <- tests the averaged slope, not the plotted one" if k == "time" else ""))

# time on the real data: does P_val_time follow the reference slope or the averaged slope?
for lab, T in (("all genes with complete fits", B.dropna(subset=["P_val_time", "fixedeff_time", "fixedeff_time_x_change_media"])),
               ("the 143", b)):
    lp = -np.log10(T.P_val_time.clip(lower=1e-300))
    print("04-30 run, %s (n %d): Spearman(-log10 P_val_time, |slope|): reference %.3f, averaged %.3f"
          % (lab, len(T), spearmanr(lp, T.fixedeff_time.abs())[0],
             spearmanr(lp, (T.fixedeff_time + 0.5 * T.fixedeff_time_x_change_media).abs())[0]))

# plotted coefficients for the 143: drawn for the 142; ADAM32 from the 04-30 run with the Rmd's transforms
# (l. 855-864; PV scale 3.1873 = samp_mean_PV - mock_mean_PV from author's reconstruction, figure_notes.md)
a = b.loc["ADAM32"]
adam = {"mock": -a.fixedeff_treatment_mock, "PV expression": 3.1873 * a.fixedeff_PV_genome, "time": 60 * a.fixedeff_time,
        "change media": a.fixedeff_change_media, "time * media": 60 * a.fixedeff_time_x_change_media}
coef = pd.concat([C, pd.DataFrame(adam, index=["ADAM32"])]).loc[G143]
for k in COLS:
    out["coef_" + k] = coef[k]
out["coef_source"] = ["04-30 run" if g == "ADAM32" else "drawn (jrn142 tables)" for g in G143]
print("ADAM32 plotted coefficients: " + ", ".join("%s %.3f" % (k, v) for k, v in adam.items()))
out.index.name = "gene"; out.to_csv("r257_p_143.csv")
print("wrote r257_p_143.csv")
