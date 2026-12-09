#!/usr/bin/env python3
"""Floor-500 rerun, step 5: Fig 3's figure-ready values on the 142 — five coefficients, each one's own p, BH per effect across
the 142 — and a check against the after-Sanity approximation (../qc_floor_option3_20261012/fig3_by_floor.csv, paper_qc_g500)."""
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests
R = pd.read_csv("fits_142.csv").set_index("gene")
bh = lambda v: multipletests(v, method="fdr_bh")[1]
cols = [("Infection", "coef_Infection", "p_own_Infection"), ("Viral RNA/cell", "coef_PV", "p_own_PV"), ("Time", "coef_Time", "p_own_Time"),
        ("GuHCl removal", "coef_GuHCl_removal", "p_own_GuHCl_removal"), ("Time x GuHCl", "coef_Time_x_GuHCl", "p_own_Time_x_GuHCl")]
A = pd.read_csv("../qc_floor_option3_20261012/fig3_by_floor.csv"); A = A[A.scenario == "paper_qc_g500"].set_index("gene").loc[R.index]
AP = {"Infection": "p_Infection", "Viral RNA/cell": "p_PV", "Time": "p_Time", "GuHCl removal": "p_GuHCl_removal", "Time x GuHCl": "p_Time_x_GuHCl"}
AC = {k: v.replace("p_", "coef_") for k, v in AP.items()}
out = pd.DataFrame(index=R.index)
print("BH < 0.05 across the 142 (own tests) | after-Sanity approximation | coef r vs approx | p Spearman vs approx")
for n, c, p in cols:
    out["coef_" + n], out["p_" + n], out["BH142_" + n] = R[c], R[p], bh(R[p])
    print("  %-15s %3d | %3d | %.4f | %.4f" % (n, (out["BH142_" + n] < 0.05).sum(), (bh(A[AP[n]]) < 0.05).sum(),
          np.corrcoef(R[c], A[AC[n]])[0, 1], spearmanr(R[p], A[AP[n]])[0]))
out.to_csv("fig3_jrn142_floor500_values.csv"); print("wrote fig3_jrn142_floor500_values.csv")
for g in ("FOS", "EGR1", "IER2", "ADAM32"):
    print("  %-6s" % g + " ".join("%s %.3g" % (n[:4], out.loc[g, "BH142_" + n]) for n, *_ in cols))
