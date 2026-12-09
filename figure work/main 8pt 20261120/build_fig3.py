#!/usr/bin/env python3
"""Figure 3 at 8 pt (author 11-20 15:35). 2026-11-20. Rebuilt as one page from the curated workbook (the same
values as the placed page): B log2 fold change vs mock per gene, C peak fold change against expression, D % of cells
expressing FOS and JUN, E and F scaled densities (letters D and E swapped 11-20 r3, author; workbook sheets keep D/F). A is cut from the placed page and inserted at 100%,
unchanged: its smallest labels are 4.1 pt and need enlarging in BioRender (told to author). Log axes read in plain numbers;
log2 without a subscript.
VALUES current/Figure 03/data curated for craig/Figure 3 data.xlsx. CHECKS B's fold changes = (AUC per 1,000 cells + 1) / (mock + 1), the pseudocount panel A states;
        C's coordinates = log2 of the sheet's mean, minimum and maximum; E's bars = pooled cells; D/F from the density table.
OUT Figure 3.{pdf,svg,png}; the vector lacks A (inserted into the PDF afterwards).
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "supp 8pt 20261120"))
import numpy as np, pandas as pd
import matplotlib.patheffects as pe
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from supp8 import ms, page, banner, letter, save, insert_panel, it, plt
HERE = os.path.dirname(os.path.abspath(__file__))
PLACED = os.path.join(HERE, "sources", "Figure 3 (placed until 20261120).pdf"); assert os.path.exists(PLACED)
WB = pd.ExcelFile(ms("current", "Figure 03", "data curated for craig", "Figure 3 data.xlsx"))
COND = ["Mock", "30 min", "60 min", "90 min", "60 + 30 min", "60 + 60 min"]
CCOL = dict(zip(COND, ["#FCFDBF", "#FE9F6D", "#DE4968", "#8C2981", "#3B0F70", "#000004"]))
LW = dict(zip(COND, [1.0, 1.0, 1.1, 1.2, 1.5, 1.9]))
BC = WB.parse("B, C plotted").set_index("gene")
DF = WB.parse("D, F plotted")
E = WB.parse("E plotted")
# ---- checks
assert len(BC) == 142
for c in COND[1:]:
    assert np.allclose(BC["fold change vs mock, " + c], (BC["AUC per 1,000 cells, " + c] + 1) / (BC["AUC per 1,000 cells, Mock"] + 1), rtol=1e-6)   # pseudocount 1
assert np.allclose(BC["log2 mean"], np.log2(BC["AUC per 1,000 cells, mean over mock, 30, 60, 90 min"]))
assert np.allclose(BC["log2 minimum"], np.log2(BC["minimum over the four"])) and np.allclose(BC["log2 maximum"], np.log2(BC["maximum over the four"]))
pk = np.log2(BC[["fold change vs mock, " + c for c in ("30 min", "60 min", "90 min")]].max(axis=1))
assert np.allclose(pk, BC["peak log2 fold change vs mock (30, 60, 90 min)"])
reps = E.dropna(subset=["sample"]); reps = reps[~reps["sample"].str.startswith("both")]
bars = E[E["sample"].astype(str).str.startswith("both")].set_index("condition")
for c in COND:
    r = reps[reps.condition == c]
    assert int(r.cells.sum()) == int(bars.loc[c, "cells"]) and abs(100 * r.iloc[:, 3].sum() / r.cells.sum() - bars.loc[c, "FOS, % of cells"]) < 1e-9
print("checks: 142 genes' fold changes and C's log2 coordinates recompute from the AUCs; E's bars pool the two samples")

H = 9.0                                    # ASM box
fig, ax_in = page(H)
banner(fig, H, "Figure 3 · Gene expression changes following early PV exposure")
top = lambda d, h: H - d - h               # axes bottom from a distance below the page top
letter(fig, H, "A", 0.06, H - 0.42)
# (committee member via author 12-04): A's blue (mock) and tan outlines were cut off. Two causes: our clip (0.24, 0.50, 3.45, 2.80)
# trimmed the tan shape's right and both shapes' bottoms, and the BioRender export's own artboard (the Form XObject's /BBox,
# 0.20-3.55 x 0.55-2.91 in) trims the blue shape, whose path runs 0.15-2.07 x 0.37-3.05 in. widened_source widens that /BBox (in
# a temporary copy; the source file is untouched) and the clip now takes in both whole shapes. The art itself is unchanged, and
# it sits where it did: same offset from page to source (0, +0.12 in).
A_CLIP, A_AT = (0.12, 0.33, 3.56, 3.07), (0.12, 0.45)   # bottom at 3.07: the blue outline ends 3.057; a stray mark sits at 3.09
def widened_source():
    import pymupdf as fz, tempfile
    d = fz.open(PLACED)
    for x, bb in ((76, "[0 0 712.56 502.44]"), (77, "[0 0 712.56 502.44]")):    # panel A's form and its inner form
        assert d.xref_get_key(x, "BBox") == ("array", bb), (x, d.xref_get_key(x, "BBox"))
        d.xref_set_key(x, "BBox", "[-60 -80 760 580]")                          # form units (0.3385 pt): room on every side
    assert d.xref_get_key(76, "Matrix") == ("array", "[.3385 0 0 .3385 14.4 441.92518]")
    out = os.path.join(tempfile.mkdtemp(), "Figure 3 source, A artboard widened.pdf"); d.save(out); return out
# ---- B
letter(fig, H, "B", 3.6, H - 0.42)
axB = ax_in(4.45, top(0.85, 1.8), 2.45, 1.8)
xs = {"Mock": 0, "30 min": 1, "60 min": 2, "90 min": 3, "60 + 30 min": 4.3, "60 + 60 min": 5.3}
for g, r in BC.iterrows():
    y1 = [0.0] + [np.log2(r["fold change vs mock, " + c]) for c in ("30 min", "60 min", "90 min")]
    axB.plot([0, 1, 2, 3], y1, color="black", lw=0.35, alpha=0.55, marker="o", ms=1.0)
    axB.plot([4.3, 5.3], np.log2([r["fold change vs mock, 60 + 30 min"], r["fold change vs mock, 60 + 60 min"]]), color="black",
             lw=0.35, alpha=0.55, marker="o", ms=1.0)
axB.set_ylim(-2, 4); axB.set_yticks([-2, -1, 0, 1, 2, 3, 4]); axB.set_yticklabels(["\u22122", "\u22121", "0", "1", "2", "3", "4"])
axB.axvline(3.65, color="0.4", lw=0.6, ls=(0, (3, 2)))
axB.set_xticks(list(xs.values())); axB.set_xticklabels(list(xs), rotation=40, ha="right", rotation_mode="anchor")
axB.set_xlim(-0.3, 5.6)
axB.set_ylabel("log2 fold change vs mock,\nAUC per 1,000 cells")
axB.text(1.5, 1.02, "GuHCl throughout", transform=axB.get_xaxis_transform(), ha="center", va="bottom", fontsize=8)
axB.text(4.8, 1.02, "GuHCl removed\nat 60 min", transform=axB.get_xaxis_transform(), ha="center", va="bottom", fontsize=8,
         linespacing=1.0)
# ---- C
letter(fig, H, "C", 0.06, H - 3.25)
axC = ax_in(0.75, top(3.45, 1.5), 2.6, 1.5)
for g, r in BC.iterrows():
    axC.plot([r["log2 minimum"], r["log2 maximum"]], [pk[g]] * 2, color="0.6", lw=0.5, zorder=1)
axC.scatter(BC["log2 mean"], pk, s=11, facecolors="white", edgecolors="black", linewidths=0.6, zorder=2)
for g in ("EGR1", "FOS", "JUN", "IER2"):
    axC.annotate(it(g), (BC.loc[g, "log2 maximum"], pk[g]), xytext=(3, 0), textcoords="offset points", va="center", fontsize=8)
axC.axhline(1, color="0.3", lw=0.6, ls=(0, (3, 2)))
axC.set_xlim(0, 12.5); axC.set_xlabel("mean log2 AUC per 1,000 cells")          # the range bars are described in the legend
axC.set_ylabel("peak log2 fold change vs mock,\nAUC per 1,000 cells")
# ---- D (was E; author 11-20: letters follow reading order)
letter(fig, H, "D", 3.6, H - 3.25)
axE = ax_in(4.45, top(3.45, 1.5), 2.45, 1.5)
for i, c in enumerate(COND):
    axE.bar(i + 0.14, bars.loc[c, "JUN, % of cells"], width=0.5, color="#c8c8c8", zorder=1)
    axE.bar(i - 0.06, bars.loc[c, "FOS, % of cells"], width=0.5, color=CCOL[c], ec="black", lw=0.6, zorder=2)
    r = reps[reps.condition == c]
    axE.scatter([i - 0.13, i + 0.01], r["FOS, % of cells"], s=10, facecolors="white", edgecolors="black", linewidths=0.6, zorder=3)
    axE.scatter([i + 0.30, i + 0.30], r["JUN, % of cells"], s=7, color="0.45", zorder=3)
axE.set_ylim(0, 100); axE.set_ylabel("cells expressing (%)")
axE.set_xticks(range(6)); axE.set_xticklabels(COND, rotation=40, ha="right", rotation_mode="anchor"); axE.tick_params(axis="x", length=0)
axE.legend(handles=[Patch(fc="white", ec="black", lw=0.6, label="FOS"), Patch(fc="#c8c8c8", label="JUN")], loc="upper left",
           frameon=False, borderaxespad=0, handlelength=1.2, prop={"style": "italic", "size": 8})
# ---- D (row 1) and F (rows 2-3): scaled densities, one key above
LWT = {c: w + 0.5 for c, w in LW.items()}       # author 11-20: thicker lines (each condition 0.5 pt heavier)
PW, PG, PH = 1.4, 0.22, 0.65
ROWS = [5.62, 6.6, 7.58]
GENES = [["FOS", "JUN", "EGR1", "IER2"], ["FOSB", "FOSL1", "FOSL2", "JUNB"], ["ATF2", "ATF3", "ATF4", "JUND"]]
for ri, (d, gs) in enumerate(zip(ROWS, GENES)):
    for k, g in enumerate(gs):
        ax = ax_in(0.62 + k * (PW + PG), top(d, PH), PW, PH)
        dd = DF[(DF.panel == ("D" if ri == 0 else "F")) & (DF.gene == g)]
        assert len(dd)
        for c in COND:
            x = dd[dd.condition == c]
            ax.plot(x.iloc[:, 7], x.iloc[:, 9], color=CCOL[c], lw=LWT[c],
                    path_effects=[pe.Stroke(linewidth=LWT[c] + 0.7, foreground="black"), pe.Normal()])
        ax.set_title(it(g), fontsize=9, pad=2); ax.set_ylim(0, 1.05); ax.set_yticks([0, 0.5, 1])
        ax.set_yticklabels(["0", "0.5", "1"] if k == 0 else [])
        xr = dd[dd.iloc[:, 9] > 0.01].iloc[:, 7].max()             # trimmed where every curve is below 1% of its peak
        xm = np.ceil(xr * 2) / 2; ax.set_xlim(0, xm)
        st = 1 if xm >= 2 else 0.5
        ax.set_xticks(np.arange(0, xm + 1e-9, st)); ax.set_xticklabels(["%g" % v for v in np.arange(0, xm + 1e-9, st)])
        if k == 0 and ri == 1: ax.set_ylabel("scaled density")
fig.text(3.75 / 7.0, (H - 8.45) / H, "log-normalized expression per cell", ha="center", va="top", fontsize=8.5)
letter(fig, H, "E", 0.06, H - 5.4)
letter(fig, H, "F", 0.06, H - 6.38)
axK = ax_in(0.62, top(8.65, 0.24), 6.3, 0.24); axK.axis("off")     # key under F, symbols full size
axK.legend(handles=[Line2D([], [], color=CCOL[c], lw=LWT[c], path_effects=[pe.Stroke(linewidth=LWT[c] + 0.7, foreground="black"),
           pe.Normal()], label=c) for c in COND], ncol=6, frameon=False, loc="center", borderaxespad=0, handlelength=2.6,
           columnspacing=1.2, fontsize=8.5)

stem = os.path.join(HERE, "Figure 3")
save(fig, stem)
insert_panel(stem, widened_source(), A_CLIP, A_AT, H)
print("wrote Figure 3.{pdf,svg,png}")
