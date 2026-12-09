#!/usr/bin/env python3
"""Figure S4 since the 11-20 evening renumbering; built from the old S5
build. r4: A's y label uses "supe"; A, C and D carry Fig 10 A's preparation numbers in a row under the axis;
D drops the run 1 / run 2 marking.
Figure S5 (was S4 until the 11-20 renumbering, G-232) at 8 pt, with the new number on its banner.
 2026-11-20. Same panels and values as the placed page
(supp_supernatant_viral_rna.py, 20261020 render). Changes:
  - internal construct names replaced (kit rule; author 11-09): BiCis -> transfection control, PV-RLuc -> replicon,
    pMO -> infectious virus; "mock stock" -> "mock virus stock"
  - 10^n tick labels with the exponent at 8 pt (was a 5.9 pt superscript); B's key says "4 million cells" (was 4 x 10^6)
  A PV genome copies per mL in the eight supernatants (3 wells each; open = not detected, Ct >= 35, drawn at Ct 35's value)
  B serum-free production time course, WT and PVR KO HAP1 at 4 and 8 million cells
  C LDH in the supernatants, beside the stocks and the kit's positive control
  D PV reads per million in every sequenced library
VALUES current/Figure S5/data curated for craig/Figure S5 data.xlsx ('A, B plotted' wells, floors and means; 'raw - LDH wells';
        'C plotted'; 'D plotted'), checked against figure work/supernatant viral RNA/data/supp_svr_*.csv.
OUT Figure S5.{pdf,svg,png} beside this script.
"""
import os
import numpy as np, pandas as pd
from matplotlib.lines import Line2D
from supp8 import ms, ms_either, page, banner, letter, save, pow10_yaxis, HERE, plt

WB = pd.ExcelFile(ms_either("current", "Figure S5", "data curated for craig", names=("Figure S5 data.xlsx", "Figure S4 data.xlsx")))   #
SV = ("figure work", "supernatant viral RNA", "data")
ab = WB.parse("A, B plotted", header=None)
i_curve = ab.index[ab[0].astype(str).eq("plate") & ab[1].astype(str).eq("slope")][0]
FLOOR = {str(int(ab.iloc[i, 0])): float(ab.iloc[i, 4]) for i in (i_curve + 1, i_curve + 2)}
i_w = ab.index[ab[0].astype(str).eq("plate") & ab[1].astype(str).eq("well") & ab[2].astype(str).eq("sample")][0]
i_m = ab.index[ab[0].astype(str).str.startswith("means per sample")][0]
wells = ab.iloc[i_w + 1:i_m - 1, :7].copy(); wells.columns = ["plate", "well", "sample", "Ct", "detected", "linear", "drawn"]
wells = wells.dropna(subset=["sample"]); wells["plate"] = wells.plate.astype(int).astype(str)
for c in ("Ct", "linear", "drawn"): wells[c] = wells[c].astype(float)
wells["detected"] = wells.detected.astype(str) == "True"
# check against the script's own outputs
cw = pd.read_csv(ms(*SV, "supp_svr_qpcr_wells.csv")); cw["plate"] = cw.plate.astype(str)
m = wells.merge(cw, left_on=["plate", "well"], right_on=["plate", "Well Position"])
assert len(m) == len(wells) == 96 and (m["sample"] == m["Sample Name"]).all()
assert np.allclose(m.linear, m.copies_per_mL_linear, rtol=1e-9) and (m.detected == m.detected_Ct_lt_35).all()
assert np.allclose(m.drawn, np.where(m.detected, m.linear, m.plate.map(FLOOR)), rtol=1e-9)
ldh = WB.parse("raw - LDH wells"); ldh.columns = ["sample", "kind", "well", "RFU"]
# The curated workbook's LDH and D sheets now carry the descriptive construct names (its 'about these names' sheet);
# map them back to the keys this script and the CSVs use. The checks below then confirm the map is the only difference.
WBN = {"WT transfection control x WT": "WT BiCis x WT", "WT transfection control x KO": "WT BiCis x KO",
       "WT infectious virus x WT": "WT pMO x WT", "WT infectious virus x KO": "WT pMO x KO"}
DCAT = {"transfection control, WT cells": "BiCis, WT cells", "transfection control, KO cells": "BiCis, KO cells",
        "replicon, WT cells": "PV-RLuc, WT cells", "replicon, KO cells": "PV-RLuc, KO cells",
        "infectious virus, WT cells": "pMO, WT cells", "infectious virus, KO cells": "pMO, KO cells"}
ldh["sample"] = ldh["sample"].replace(WBN)
cl = pd.read_csv(ms(*SV, "supp_svr_ldh.csv")); assert (ldh.RFU.values == cl.RFU.values).all() and (ldh["sample"].values == cl["sample"].values).all()
cmean = WB.parse("C plotted").set_index("sample")["mean RFU (the bar)"]; cmean.index = cmean.index.map(lambda k: WBN.get(k, k))
assert np.allclose(ldh.groupby("sample").RFU.mean().loc[cmean.index].values, cmean.values)
dd = WB.parse("D plotted"); dd.columns = ["library", "cat", "recip", "run", "pvpm"]; dd["cat"] = dd.cat.replace(DCAT)
cp = pd.read_csv(ms(*SV, "supp_svr_pv_reads.csv")).set_index("library")
assert len(dd) == 80 and np.allclose(cp.loc[dd.library, "PV_per_million"].values, dd.pvpm.values, rtol=1e-9)
print("checks: 96 qPCR wells, floors %s, 36 LDH wells and 12 means, 80 libraries' PV reads equal the script's CSVs"
      % {k: round(v) for k, v in FLOOR.items()})

C_WT, C_KO = "#1F6FB2", "#C86A00"
#: Fig 10 A's new names; donor and recipient labels kept ('WT → KO' = made in WT cells, given to KO)
SUPE = [("WT infected supe", "PV-WT, MOI = 10, WT cells"), ("KO infected supe", "PV-WT, MOI = 10, PVR KO cells"),
        ("WT BiCis x WT", "transfected GFP/RFP control, WT → WT"), ("WT BiCis x KO", "transfected GFP/RFP control, WT → KO"),
        ("WT RLuc x WT", "transfected PV replicon, WT → WT"), ("WT RLuc x KO", "transfected PV replicon, WT → KO"),
        ("WT pMO x WT", "transfected PV RNA, WT → WT"), ("WT pMO x KO", "transfected PV RNA, WT → KO")]
H = 9.0                                    # ASM box
HA, HC, HD = 1.5, 1.0, 1.0                   # panel heights, inches (1.6, 1.1, 1.1 -> room for the longer names)
fig, ax_in = page(H)
banner(fig, H, "Figure S5 · Viral RNA content of the supernatant inocula and of the sequenced libraries")

def prep_row(ax, nums):
    """Fig 10 A's preparation numbers in one row under the axis; names below, rotated."""
    tr = ax.get_xaxis_transform(); h = ax.get_position().height * H
    for x, n in enumerate(nums):
        if n != "": ax.text(x, -0.05 / h, str(n), transform=tr, ha="center", va="top", fontsize=8, fontweight="bold")   #
    ax.text(-0.012, -0.05 / h, "preparation", transform=ax.transAxes, ha="right", va="top", fontsize=8, color="#444444")
    ax.tick_params(axis="x", pad=14)

# A
yA = H - 0.7 - HA
axA = ax_in(0.95, yA, 2.55, HA)
for i, (name, _) in enumerate(SUPE):
    w = wells[(wells.plate == "20260421") & (wells["sample"] == name)]
    det = bool(w.detected.all())
    axA.scatter(np.full(len(w), i) + np.array([-0.14, 0, 0.14]), w.drawn, s=18, facecolors="black" if det else "none",
                edgecolors="black", linewidths=0.9, zorder=3)
    if det:
        axA.plot([i - 0.28, i + 0.28], [w.linear.mean()] * 2, color="black", lw=1.4)
axA.axhline(FLOOR["20260421"], color="#888888", ls=(0, (3, 2)), lw=0.9)
axA.text(len(SUPE) - 0.5, FLOOR["20260421"] * 1.8, "not detected (Ct ≥ 35)", ha="right", va="bottom", fontsize=8, color="#555555")
axA.set_yscale("log"); axA.set_ylim(6e3, 1.2e10); pow10_yaxis(fig, axA, [4, 5, 6, 7, 8, 9])
axA.set_xticks(range(len(SUPE))); axA.set_xticklabels([s[1] for s in SUPE], rotation=45, ha="right", rotation_mode="anchor")
axA.set_xlim(-0.6, len(SUPE) - 0.4)
axA.set_ylabel("PV genome copies\nper mL supe", labelpad=16)
prep_row(axA, [3, 4, 5, 5, 7, 7, 9, 9])
letter(fig, H, "A", 0.08, H - 0.42)

# B
axB = ax_in(4.45, yA, 2.45, HA)
pw = wells[wells.plate == "20260410"].copy()
pw["geno"] = pw["sample"].str.extract(r"^(WT|PVR KO)")[0]; pw["cells"] = pw["sample"].str.extract(r"(\d) million")[0]
pw["t"] = pw["sample"].str.extract(r"million (.*)$")[0].map({"inoc": 0, "2 hpi": 2, "3 hpi": 3, "4 hpi": 4, "5 hpi": 5, "6 hpi": 6, "7 hpi": 7})
assert pw.t.notna().all()
for (geno, cells), g in pw.groupby(["geno", "cells"]):
    mean = g.groupby("t").linear.mean()
    col = C_WT if geno == "WT" else C_KO; filled = cells == "4"
    grown = mean[mean.index > 0]
    axB.plot(grown.index, grown.values, color=col, ls="-" if filled else (0, (4, 2)), lw=1.3, marker="o", ms=4,
             mfc=col if filled else "white", mec=col, mew=0.9)
    axB.plot([0], [mean[0]], ls="none", marker="o", ms=4, mfc=col if filled else "white", mec=col, mew=0.9)
axB.axhline(FLOOR["20260410"], color="#888888", ls=(0, (3, 2)), lw=0.9)
axB.set_yscale("log"); axB.set_ylim(4e3, 5e9); pow10_yaxis(fig, axB, [4, 5, 6, 7, 8, 9])
axB.set_xticks([0, 2, 3, 4, 5, 6, 7]); axB.set_xticklabels(["inoculum", "2", "3", "4", "5", "6", "7"]); axB.set_xlim(-0.7, 7.4)
axB.set_xlabel("hours post infection (serum-free)")
axB.set_ylabel("PV genome copies per mL", labelpad=16)
axB.legend(handles=[Line2D([], [], color=C_WT, marker="o", ms=4, lw=1.3, label="WT HAP1, 4 million cells"),
                    Line2D([], [], color=C_WT, marker="o", ms=4, mfc="white", ls=(0, (4, 2)), lw=1.3, label="WT HAP1, 8 million"),
                    Line2D([], [], color=C_KO, marker="o", ms=4, lw=1.3, label="PVR KO, 4 million"),
                    Line2D([], [], color=C_KO, marker="o", ms=4, mfc="white", ls=(0, (4, 2)), lw=1.3, label="PVR KO, 8 million")],
           frameon=False, ncol=1, loc="upper left", bbox_to_anchor=(0.0, -0.33), handlelength=2.4, borderaxespad=0, labelspacing=0.35)
letter(fig, H, "B", 3.6, H - 0.42)

# C
yC = yA - 1.85 - HC
axC = ax_in(0.95, yC, 5.95, HC)
order = [s[0] for s in SUPE] + ["HeLa mock stock", "PV-WT stock 1:5 in water", "PV-WT stock", "LDH positive control"]
short = [s[1] for s in SUPE] + ["HeLa mock virus stock", "PV-WT stock, 1:5", "PV-WT stock", "LDH positive control"]
for i, name in enumerate(order):
    w = ldh[ldh["sample"] == name]; kind = w.kind.iloc[0]
    col = {"supernatant": "black", "stock": "#8C2981", "control": "#777777"}[kind]
    axC.scatter(np.full(len(w), i) + np.array([-0.14, 0, 0.14]), w.RFU, s=14, color=col, linewidths=0, zorder=3)
    axC.plot([i - 0.28, i + 0.28], [cmean[name]] * 2, color=col, lw=1.4)
axC.set_yscale("log"); axC.set_ylim(3.5e3, 8e5); pow10_yaxis(fig, axC, [4, 5])
axC.set_xticks(range(len(order))); axC.set_xticklabels(short, rotation=25, ha="right", rotation_mode="anchor")   #: longer names, 30 -> 25 deg
axC.set_xlim(-0.6, len(order) - 0.4); axC.set_ylabel("LDH signal (RFU)", labelpad=16)
prep_row(axC, [3, 4, 5, 5, 7, 7, 9, 9, 11, "1, 2", "1, 2", ""])
letter(fig, H, "C", 0.08, yC + HC + 0.32)

# D
CAT = {"untreated": "untreated", "mock stock": "HeLa mock virus stock", "infection": "PV-WT, MOI = 1", "infection + serum": "PV-WT, MOI = 1 (+ serum)",
       "supe, infected WT": "supe, PV-WT, MOI = 10, WT", "supe, infected KO": "supe, PV-WT, MOI = 10, KO",
       "BiCis, WT cells": "transfected GFP/RFP control, WT cells", "BiCis, KO cells": "transfected GFP/RFP control, KO cells",
       "PV-RLuc, WT cells": "transfected PV replicon, WT cells", "PV-RLuc, KO cells": "transfected PV replicon, KO cells",
       "pMO, WT cells": "transfected PV RNA, WT cells", "pMO, KO cells": "transfected PV RNA, KO cells"}     #
assert set(dd.cat) == set(CAT)
yD = 1.3                                     #: room for the longer names
axD = ax_in(0.95, yD, 5.95, HD)
rng = np.random.default_rng(0)
for i, cat in enumerate(CAT):
    for _, r in dd[dd.cat == cat].iterrows():
        col = C_WT if r.recip == "WT" else C_KO
        x = i + (-0.17 if r.recip == "WT" else 0.17) + rng.uniform(-0.09, 0.09)
        axD.scatter(x, r.pvpm, s=14, edgecolors=col, facecolors=col, linewidths=0.9, zorder=3)     # run marking dropped (r4)
axD.set_yscale("log"); axD.set_ylim(4, 1.2e5); pow10_yaxis(fig, axD, [1, 2, 3, 4, 5])
axD.set_xticks(range(len(CAT))); axD.set_xticklabels(list(CAT.values()), rotation=25, ha="right", rotation_mode="anchor")
axD.set_xlim(-0.6, len(CAT) - 0.4); axD.set_ylabel("PV reads per million", labelpad=16)
prep_row(axD, ["", 11, 2, 1, 3, 4, 5, 6, 7, 8, 9, 10])   # infection (no serum) = 2, + serum = 1 (11-30)
axD.legend(handles=[Line2D([], [], marker="o", ls="none", color=C_WT, ms=4.5, label="WT recipient cells"),
                    Line2D([], [], marker="o", ls="none", color=C_KO, ms=4.5, label="PVR KO recipient cells")],
           frameon=False, ncol=4, loc="lower left", bbox_to_anchor=(0, 1.02), columnspacing=1.2, handletextpad=0.3, borderaxespad=0)
letter(fig, H, "D", 0.08, yD + HD + 0.42)

save(fig, os.path.join(HERE, "Figure S5"))   #: S4 -> S5
print("wrote Figure S5.{pdf,svg,png}")
