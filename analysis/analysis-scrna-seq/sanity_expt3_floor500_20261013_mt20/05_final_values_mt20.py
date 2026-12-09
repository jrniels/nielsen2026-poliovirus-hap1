#!/usr/bin/env python3
""", Sanity at < 20% mt, step 5: Fig 4's figure-ready values. 2026-12-06.
("fig3" in the file names is today's Fig 4, mixed-effects-drivers; the names follow the 10% files one for one.)
  fig3_jrn142_floor500_values_mt20.csv as../sanity_expt3_floor500_20261013/05_final_values.py: five coefficients,
                                            each one's own lmerTest p, BH per effect across the 142 (GuHCl removal at t = 0)
  fig3_jrn142_floor500_t90_values_mt20.csv as../r292_time_centering_20261015/compare_t90.py: Time, GuHCl removal and
                                            Time x GuHCl from the model centred at 90 min, the version Fig 4 draws (/)
Check: build on the 10% run's fits_142.csv and time_model_t90.csv reproduces both 10% files.
Then 20% against 10%: BH < 0.05 counts per effect, and coefficient agreement on the genes both lists share.

  ~/Library/jupyterlab-desktop/jlab_server/bin/python3 -I 05_final_values_mt20.py | tee 05_final_values_mt20.out.txt
"""
import hashlib, os, numpy as np, pandas as pd
from statsmodels.stats.multitest import multipletests

HERE = os.path.dirname(os.path.abspath(__file__))
TEN = os.path.join(HERE, "../sanity_expt3_floor500_20261013/")
T90 = os.path.join(HERE, "../r292_time_centering_20261015/")
MD5 = {TEN + "fits_142.csv": "3fa4c85af06e858be44b9e92b49993ca", TEN + "fig3_jrn142_floor500_values.csv": "8aa8cc2fea82340dbffc9f9a7db3f521",
       T90 + "time_model_t90.csv": "1db92704a73d638872155f7e088cbb23",
       T90 + "fig3_jrn142_floor500_t90_values.csv": "fe94aeeec8984e0e97590517368ed2d3"}


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


for p, h in MD5.items():
    assert md5(p) == h, "input changed on disk: " + p
bh = lambda v: multipletests(v, method="fdr_bh")[1]
COLS = [("Infection", "coef_Infection", "p_own_Infection"), ("Viral RNA/cell", "coef_PV", "p_own_PV"), ("Time", "coef_Time", "p_own_Time"),
        ("GuHCl removal", "coef_GuHCl_removal", "p_own_GuHCl_removal"), ("Time x GuHCl", "coef_Time_x_GuHCl", "p_own_Time_x_GuHCl")]


def build(fits, t90):
    R = pd.read_csv(fits).set_index("gene")
    out = pd.DataFrame(index=R.index)
    for n, c, p in COLS:
        out["coef_" + n], out["p_" + n], out["BH142_" + n] = R[c], R[p], bh(R[p])
    T = pd.read_csv(t90).set_index("gene").loc[out.index]
    O = out.copy()
    for col, cc, pc in (("Time", "coef_Time", "p_Time"), ("GuHCl removal", "coef_GuHCl_removal_t90", "p_GuHCl_removal_t90"),
                        ("Time x GuHCl", "coef_Time_x_GuHCl", "p_Time_x_GuHCl")):
        O["coef_" + col], O["p_" + col] = T[cc], T[pc]; O["BH142_" + col] = bh(O["p_" + col])
    return out, O


def same(a, ref):
    r = pd.read_csv(ref, index_col=0)
    assert list(r.columns) == list(a.columns) and list(r.index) == list(a.index), ref
    return np.abs(a.values - r.values).max() / 1.0


o10, n10 = build(TEN + "fits_142.csv", T90 + "time_model_t90.csv")
d1, d2 = same(o10, TEN + "fig3_jrn142_floor500_values.csv"), same(n10, T90 + "fig3_jrn142_floor500_t90_values.csv")
assert d1 < 1e-12 and d2 < 1e-12, (d1, d2)
print("check: build() on the 10%% fits reproduces fig3_jrn142_floor500_values.csv and fig3_jrn142_floor500_t90_values.csv "
      "(max |diff| %.0e, %.0e)" % (d1, d2))

o20, n20 = build(os.path.join(HERE, "fits_142_mt20.csv"), os.path.join(HERE, "time_model_t90_mt20.csv"))
o20.to_csv(os.path.join(HERE, "fig3_jrn142_floor500_values_mt20.csv"))
n20.to_csv(os.path.join(HERE, "fig3_jrn142_floor500_t90_values_mt20.csv"))
shared = sorted(set(n10.index) & set(n20.index))
print("\nFig 4 as drawn (GuHCl removal at 90 min), 142 genes each; %d shared (20%% list +%s -%s):"
      % (len(shared), ",".join(sorted(set(n20.index) - set(n10.index))), ",".join(sorted(set(n10.index) - set(n20.index)))))
print("  %-15s %8s %8s %10s %12s %12s" % ("effect", "BH<.05 10%", "20%", "coef r", "sign flips", "BH call flips"))
for n, *_ in COLS:
    a, b = n10.loc[shared, "coef_" + n], n20.loc[shared, "coef_" + n]
    fa, fb = n10.loc[shared, "BH142_" + n] < 0.05, n20.loc[shared, "BH142_" + n] < 0.05
    print("  %-15s %8d %8d %10.4f %12d %12d" % (n, (n10["BH142_" + n] < 0.05).sum(), (n20["BH142_" + n] < 0.05).sum(),
          np.corrcoef(a, b)[0, 1], int((np.sign(a) != np.sign(b)).sum()), int((fa != fb).sum())))
    if (fa != fb).any():
        print("      BH calls that change: " + ", ".join("%s %s" % (g, "gained" if fb[g] else "lost") for g in fa.index[fa != fb]))
print("  at t = 0 (10-13 version): BH < 0.05 10%% %s | 20%% %s" % (
      {n: int((o10["BH142_" + n] < 0.05).sum()) for n, *_ in COLS}, {n: int((o20["BH142_" + n] < 0.05).sum()) for n, *_ in COLS}))
for g in ("FOS", "EGR1", "IER2", "ADAM32", "ST8SIA5"):
    if g in n20.index:
        print("  %-7s 20%%: " % g + " ".join("%s %.3f (BH %.2g)" % (n[:4], n20.loc[g, "coef_" + n], n20.loc[g, "BH142_" + n]) for n, *_ in COLS))
print("wrote fig3_jrn142_floor500_values_mt20.csv, fig3_jrn142_floor500_t90_values_mt20.csv")
