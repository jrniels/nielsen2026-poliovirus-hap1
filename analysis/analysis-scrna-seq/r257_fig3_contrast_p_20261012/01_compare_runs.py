#!/usr/bin/env python3
""" step 1: how closely do Fig 3's drawn values (jrn142 tables; run not on disk) match collaborator's 04-30 run?"""
import numpy as np, pandas as pd
from scipy.stats import spearmanr
F3 = "./figure work/mixed effects/data/"
B = pd.read_csv("./pv_single_cell-main/analysis/"
                "processed_chunks_genes_complete_data_expt3_2025-04-30.csv").set_index("gene")
C = pd.read_csv(F3 + "jrn142 heatmap - fixed effects.csv").set_index("gene")
P = pd.read_csv(F3 + "jrn142 heatmap - pvalues.csv").set_index("gene")
g = C.index; assert len(g) == 142 and g.isin(B.index).all()
print("142 drawn genes, all in the 04-30 table (19,786 genes); ADAM32 in it:", "ADAM32" in B.index)
b = B.loc[g]
# heatmap transforms (Rmd l. 855-864); PV scale fitted, not assumed
coef04 = {"mock": -b.fixedeff_treatment_mock, "time": 60 * b.fixedeff_time,
          "change media": b.fixedeff_change_media, "time * media": 60 * b.fixedeff_time_x_change_media,
          "PV expression": b.fixedeff_PV_genome}
p04 = {"mock": b.P_val_treat, "PV expression": b.P_val_PVgen, "time": b.P_val_time,
       "change media": b.P_val_change_media, "time * media": b.P_val_time_x_change_media}
print("\ncolumn          coef r   median ratio drawn/04-30   p: Spearman(drawn, 04-30 same column)")
for k in C.columns:
    r = np.corrcoef(C[k], coef04[k])[0, 1]; ratio = np.median(C[k] / coef04[k])
    print("%-15s %.4f   %8.3f                   %.4f" % (k, r, ratio, spearmanr(P[k], p04[k])[0]))
print("\nInfection drawn p vs 04-30: Spearman with P_val_treat %.3f, with P_val_mock %.3f"
      % (spearmanr(P["mock"], b.P_val_treat)[0], spearmanr(P["mock"], b.P_val_mock)[0]))
