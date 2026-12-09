#!/usr/bin/env python3
"""Figure 2 at 8 pt (author 11-20 15:35). 2026-11-20. Rebuilt as one page from the curated workbook (the same
values as the placed page): r3: B PV RNA per cell as scaled densities beside A; C the cell-count flow running left
to right, removals under its arrows, cells per condition as six tiles beneath; D % mitochondrial RNA per cell by replicate,
one full-width row. Letters follow reading order (was: B flow, C mtRNA, D densities). A is cut from the placed page and inserted at 100% scale, unchanged: its labels are 6.6 pt
and need enlarging in BioRender by 1.21x (told to author).
VALUES current/Figure 02/data curated for craig/Figure 2 data.xlsx; CHECKS the flow's counts add up from the barcodes sheet;
        C's 17,476 cells by condition equal B; D is drawn from the sheet's own density table.: D (% mtRNA per cell by condition and replicate) moves to Fig S1 C (build_s1.py); its two incubation rows
        become a table under A's schematic, one row per condition. Fig 2 is A-C. B is taller so the right column ends with the
        table. A's art is author's BioRender, being relabelled (PV addition; GuHCl vs GuHCl-free medium): until the export
        arrives A is the old art at the same size; the table and page follow A_CLIP's height.
OUT Figure 2.{pdf,svg,png}; the vector lacks A (inserted into the PDF afterwards).
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "supp 8pt 20261120"))
import numpy as np, pandas as pd
import matplotlib.patheffects as pe
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch
from supp8 import ms, page, banner, letter, save, insert_panel, plt
HERE = os.path.dirname(os.path.abspath(__file__))
PLACED = os.path.join(HERE, "sources", "Figure 2 (placed until 20261120).pdf")   # the old page; A is cut from it
assert os.path.exists(PLACED)
WB = pd.ExcelFile(ms("current", "Figure 02", "data curated for craig", "Figure 2 data.xlsx"))
COND = ["Mock", "30 min", "60 min", "90 min", "60 + 30 min", "60 + 60 min"]
CCOL = dict(zip(COND, ["#FCFDBF", "#FE9F6D", "#DE4968", "#8C2981", "#3B0F70", "#000004"]))
DOT = dict(CCOL, Mock="#c9c47a")                       # pale mock points need a darker tint to show
INC = {"Mock": ("60 min GuHCl", "60 min GuHCl"), "30 min": ("30 min PV + GuHCl", "none"), "60 min": ("60 min PV + GuHCl", "none"),
       "90 min": ("60 min PV + GuHCl", "30 min GuHCl"), "60 + 30 min": ("60 min PV + GuHCl", "30 min uninhibited"),
       "60 + 60 min": ("60 min PV + GuHCl", "60 min uninhibited")}
B = WB.parse("B plotted").dropna().set_index("step")["count"].astype(int)
bc = WB.parse("raw - barcodes").set_index(WB.parse("raw - barcodes").columns[0]).iloc[:, 0]
cells = WB.parse("C, D per cell"); cells.columns = ["bc", "sample", "cond", "mt", "pv"]
D = WB.parse("D plotted")                                  # B's densities (sheet named before the letters)
# ---- checks
assert B["cell-associated barcodes"] == bc.sum() == 24610 and B["one tag: cells"] == bc["1 tag assigned"]
assert B["two or more tags (removed)"] == bc["More than 1 tag assigned"] and B["no tag (removed)"] == bc["No tag assigned"] + bc["No tag molecules"]
assert B["one tag: cells"] - B["≥ 10% mitochondrial RNA (removed)"] - B["≥ 70,000 UMIs (removed)"] == B["pass both"]
assert B["pass both"] - B["< 500 genes detected (removed)"] == B["cells analyzed"] == len(cells) == 17476
NC = {c: int(B["cells analyzed: " + c]) for c in COND}
assert NC == cells.groupby("cond").size().to_dict() and sum(NC.values()) == 17476
assert (cells.mt <= 10).all()
print("checks: flow counts add up (24,610 -> 17,925 -> 17,517 -> 17,476); C's cells by condition equal B's boxes")

A_CLIP, A_AT = (0.27, 0.52, 3.72, 2.95), (0.20, 0.62)      # placed page inches; placed into this page at 100%
#: layout from the top, in inches: A's art, its incubation table, then C's flow; the page ends under C's tiles
TT = A_AT[1] + (A_CLIP[3] - A_CLIP[1]) + 0.2               # incubation table top
TRH = 0.17                                                 # table row height
TB = TT + 7 * TRH                                          # table bottom (header + six conditions)
TC = TB + 0.38                                             # top of C's row (was 3.35)
H = round(TC + 0.1 + 0.62 + 0.88 + 0.46 + 0.14, 2)          # tiles' bottom + margin (was 8.05 with D)
fig, ax_in = page(H)
banner(fig, H, "Figure 2 · Single-cell transcriptomic responses following early PV exposure")
letter(fig, H, "A", 0.06, H - 0.42)
axF = ax_in(0, 0, 7.0, H); axF.axis("off"); axF.set_xlim(0, 7.0); axF.set_ylim(H, 0)   # inches, y down
REND = fig.canvas.get_renderer()

# ---- B: PV RNA per cell, scaled densities, beside A
BX0 = A_AT[0] + (A_CLIP[2] - A_CLIP[0]) + 0.75
letter(fig, H, "B", BX0 - 0.6, H - 0.42)
B_BOT = TB - 0.47                                          #: x label's two lines end level with A's table
axD = ax_in(BX0, H - B_BOT, 6.9 - BX0, B_BOT - 0.8)
for c in COND:
    d = D[D.condition == c]
    axD.plot(d.iloc[:, 5], d.iloc[:, 7], color=CCOL[c], lw=1.5, label=c,
             path_effects=[pe.Stroke(linewidth=2.2, foreground="black"), pe.Normal()])
xr = D[D.iloc[:, 7] > 0.01].iloc[:, 5].max()               # trimmed where every curve is below 1% of its peak
axD.set_xlim(0, np.ceil(xr)); axD.set_ylim(0, 1.05); axD.set_yticks([0, 0.5, 1])
axD.set_xlabel("PV RNA per cell\n(log-normalized expression)"); axD.set_ylabel("scaled density")
axD.legend(ncol=1, frameon=False, loc="upper right", handlelength=1.8, borderaxespad=0.1, labelspacing=0.3)

# ---- A's incubation table (were the two rows under old D)
TXC = (A_AT[0] + 0.05, A_AT[0] + 0.95, A_AT[0] + 2.25)      # condition; incubation 1; incubation 2 (left edges)
TXR = A_AT[0] + (A_CLIP[2] - A_CLIP[0]) - 0.05             # rules end at A's right edge
for yy, lw in ((TT, 0.8), (TT + TRH, 0.5), (TB, 0.8)):
    axF.plot([TXC[0], TXR], [yy, yy], color="black", lw=lw)
for k_ in (0, 1):
    axF.text(TXC[k_ + 1], TT + TRH / 2, "Incubation %d" % (k_ + 1), va="center", fontsize=8, style="italic", weight="bold")
for i, c in enumerate(COND):
    yy = TT + (i + 1.5) * TRH
    axF.text(TXC[0], yy, c, va="center", fontsize=8)
    for k_ in (0, 1):
        t = axF.text(TXC[k_ + 1], yy, INC[c][k_], va="center", fontsize=8, style="italic")
        assert TXC[k_ + 1] + t.get_window_extent(REND).width / fig.dpi < (TXC[2] - 0.08 if k_ == 0 else TXR), INC[c][k_]

# ---- C: the cell-count flow, left to right
letter(fig, H, "C", 0.06, H - TC + 0.02)
BW_, BH_, GAPX = 1.02, 0.62, 0.45
X0C = 0.3
def fbox(x, big, head):
    axF.add_patch(FancyBboxPatch((x, TC + 0.1), BW_, BH_, boxstyle="round,pad=0,rounding_size=0.05", fc="#ebebeb", ec="none"))
    axF.text(x + BW_ / 2, TC + 0.1 + 0.2, big, fontsize=10.5, weight="bold", ha="center", va="center")
    t = axF.text(x + BW_ / 2, TC + 0.1 + 0.46, head, fontsize=8, ha="center", va="center", linespacing=1.0)
    assert t.get_window_extent(REND).width / fig.dpi < BW_ - 0.04, head
def farrow(x0, x1, notes):
    y = TC + 0.1 + BH_ / 2
    axF.annotate("", (x1 - 0.03, y), (x0 + 0.03, y), arrowprops=dict(arrowstyle="-|>", lw=0.8, color="black", mutation_scale=7))
    yy = TC + 0.1 + BH_ + 0.08
    for n, t in notes:                                       # removals under the arrow
        axF.text((x0 + x1) / 2, yy, "−" + n, fontsize=8, weight="bold", ha="center", va="top")
        axF.text((x0 + x1) / 2, yy + 0.14, t, fontsize=8, ha="center", va="top", linespacing=1.0)
        yy += 0.14 + 0.12 * (t.count("\n") + 1) + 0.04
STEPS = [(format(B["cell-associated barcodes"], ","), "cell barcodes"),
         (format(B["one tag: cells"], ","), "cells with one\nsample tag"),
         (format(B["pass both"], ","), "cells passing\nmtRNA, size filters"),
         (format(B["cells analyzed"], ","), "cells analyzed")]   # US spelling, workbook too
NOTES = [[(format(B["two or more tags (removed)"], ","), "two or more tags"), (format(B["no tag (removed)"], ","), "no tag")],
         [(format(B["≥ 10% mitochondrial RNA (removed)"], ","), "> 10% mtRNA"), (format(B["≥ 70,000 UMIs (removed)"], ","), "> 70,000 transcripts")],
         [(format(B["< 500 genes detected (removed)"], ","), "< 500 genes")]]
xs_ = [X0C + k * (BW_ + GAPX) for k in range(4)]
for k, (big, head) in enumerate(STEPS):
    fbox(xs_[k], big, head)
    if k: farrow(xs_[k - 1] + BW_, xs_[k], NOTES[k - 1])
assert B["Scrublet doublet calls, analyzed (kept)"] == 172
XN = xs_[3] + BW_ + 0.1
tN = axF.text(XN, TC + 0.1 + 0.04, "≥ 500 genes;\n172 possible\ndoublets (Scrublet)\nkept, Fig. S1A", fontsize=8,
              va="top", linespacing=1.05)
assert XN + tN.get_window_extent(REND).width / fig.dpi < 6.95
# cells per condition: six tiles under the flow, an arrow down from "cells analyzed"
TY = TC + 0.1 + BH_ + 0.88                         # below the two-line removal notes
CW_, CH_, CG = 1.02, 0.46, 0.08
TX0 = (7.0 - (6 * CW_ + 5 * CG)) / 2
axF.annotate("", (xs_[3] + BW_ / 2, TY - 0.04), (xs_[3] + BW_ / 2, TC + 0.1 + BH_ + 0.02),
             arrowprops=dict(arrowstyle="-|>", lw=0.8, color="black", mutation_scale=7))
for k, c in enumerate(COND):
    cx_ = TX0 + k * (CW_ + CG)
    axF.add_patch(FancyBboxPatch((cx_, TY), CW_, CH_, boxstyle="round,pad=0,rounding_size=0.04", fc=CCOL[c],
                                 ec="black" if c == "Mock" else "none", lw=0.6))
    tc = "black" if c in ("Mock", "30 min") else "white"
    axF.text(cx_ + CW_ / 2, TY + 0.14, c, ha="center", va="center", fontsize=8, color=tc)
    axF.text(cx_ + CW_ / 2, TY + 0.32, format(NC[c], ","), ha="center", va="center", fontsize=9, weight="bold", color=tc)
TILES_BOTTOM = TY + CH_

# ---- old D, % mtRNA per cell by replicate, is now Fig S1 C (build_s1.py)
print("RG94 layout: table %.2f-%.2f in from the top; B's axes %.2f-%.2f; C's tiles end %.2f; page %.2f in" % (TT, TB, 0.8, B_BOT, TILES_BOTTOM, H))
assert H <= 9.0 and H - TILES_BOTTOM >= 0.1

stem = os.path.join(HERE, "Figure 2")
save(fig, stem)
insert_panel(stem, PLACED, A_CLIP, A_AT, H)
print("wrote Figure 2.{pdf,svg,png}")
