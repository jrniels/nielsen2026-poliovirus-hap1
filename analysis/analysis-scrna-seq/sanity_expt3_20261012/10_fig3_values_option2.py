#!/usr/bin/env python3
"""Option 2: Fig 3 with the 19 share-rule cells (PV >= 10% of UMIs)
excluded from all three models. Fits from 09_fit_without_19.R; the Viral RNA/cell display scale is recomputed without the
19 (Rmd l. 831-843). Writes the figure-ready table with each coefficient's own p and BH per effect across the 143, plus the
all-cells count beside it for the methods."""
import pandas as pd, numpy as np
from statsmodels.stats.multitest import multipletests
L = pd.read_csv("sanity_long_143.csv.gz", usecols=["sample", "barcode", "PV_genome", "treatment"]).drop_duplicates(["sample", "barcode"])
p = pd.read_csv("droplets_19_profile.csv"); k = set(p.sample_id.str.replace("GuHCl", "guhcl").str.lower() + "|" + p.barcode)
x = L[~(L["sample"] + "|" + L.barcode).isin(k)]; assert len(L) - len(x) == 19
scale = x[x.treatment != "mock"].PV_genome.mean() - x[x.treatment == "mock"].PV_genome.mean()
old = pd.read_csv("pv_scale.csv"); old = (old.samp_mean_PV - old.mock_mean_PV)[0]
R = pd.read_csv("fits_143_without19.csv").set_index("gene"); A = pd.read_csv("fits_143.csv").set_index("gene").loc[R.index]
R["coef_PV"] = R.coef_PV / old * scale
bh = lambda v: multipletests(v, method="fdr_bh")[1]
cols = [("Infection", "coef_Infection", "p_own_Infection"), ("Viral RNA/cell", "coef_PV", "p_own_PV"),
        ("Time", "coef_Time", "p_own_Time"), ("GuHCl removal", "coef_GuHCl_removal", "p_own_GuHCl_removal"),
        ("Time x GuHCl", "coef_Time_x_GuHCl", "p_own_Time_x_GuHCl")]
out = pd.DataFrame(index=R.index)
print("cells %d (17,925 - 19) | Viral RNA/cell scale %.4f (all cells %.4f)" % (len(x), scale, old))
print("BH < 0.05 across the 143, own tests — option 2 (all cells, for the methods):")
for n, c, pc in cols:
    out["coef_" + n], out["p_" + n], out["BH143_" + n] = R[c], R[pc], bh(R[pc])
    print("  %-15s %3d  (%d)" % (n, (out["BH143_" + n] < 0.05).sum(), (bh(A[pc]) < 0.05).sum()))
out.to_csv("fig3_jrn143_values_option2.csv")
print("wrote fig3_jrn143_values_option2.csv")
