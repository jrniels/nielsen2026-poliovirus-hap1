#!/usr/bin/env python3
"""Figure S2 at 8 pt with its banner (S2 keeps its number). 2026-11-20 (author: every supplement before
tonight's narration). Same panels, words and values as the placed S2. One change to reach 8 pt: the log axes' labels were
10^n with 6 pt superscripts; they are now decimals, and the cells with no PV UMI sit on a tick labelled 0 below an axis
break (was: "0 drawn at 10^-6" in the axis title).
  A PV share of each cell's UMIs by condition (17,517 cells that passed the mtRNA and total-count filter); bar = median;
     dashed line = mock's 99th percentile.
  B Genes detected against PV share for the same cells; open circles = PV-dominated (share >= 10%); the >= 500-genes floor
     (dashed) and the 10% line (dotted), with the cells in each quadrant at its top corner.
SOURCE figure work/scRNA-seq QC/data/supp_scqc_cells.csv (supp_scrnaseq_qc.py --extract)
CHECKS every cell's PV share and genes detected, mock's 99th percentile and the four quadrant counts equal
        current/Figure S2/data curated for craig/Figure S2 data.xlsx, sheet 'A, B plotted'.
OUT Figure S2.{pdf,svg,png} beside this script.
"""
import os
import numpy as np, pandas as pd
from matplotlib.lines import Line2D
from supp8 import ms, page, banner, letter, save, HERE, plt

cells = pd.read_csv(ms("figure work", "scRNA-seq QC", "data", "supp_scqc_cells.csv"))
WB = pd.read_excel(ms("current", "Figure S2", "data curated for craig", "Figure S2 data.xlsx"), sheet_name="A, B plotted")
COND = ["mock", "30/0", "60/0", "60/30 guhcl", "60/30 medium", "60/60 medium"]
NAME = {"mock": "Mock", "30/0": "30 min", "60/0": "60 min", "60/30 guhcl": "90 min", "60/30 medium": "60 + 30 min",
        "60/60 medium": "60 + 60 min"}
MAGMA6 = ["#000004", "#3B0F70", "#8C2981", "#DE4968", "#FE9F6D", "#FCFDBF"]
COL = dict(zip(COND, reversed(MAGMA6))); COL["mock"] = "#a8a14a"
DOM, FLOOR, ZERO = 0.10, 500, 1e-6

# ---- checks against the workbook
assert len(cells) == len(WB) == 17517
w = WB.set_index("cell barcode")
c = cells.assign(key=cells.barcode)
assert c.barcode.is_unique and set(c.barcode) == set(w.index)
w = w.loc[c.barcode]
assert np.abs(w.iloc[:, 2].values - c.PV_share.values).max() < 1e-9 and (w.iloc[:, 3].values == c.n_genes_by_counts.values).all()
p99 = cells[cells.condition == "mock"].PV_share.quantile(0.99)
assert abs(WB.iloc[0, 7] - p99) < 1e-9
hi, lo = cells.PV_share >= DOM, cells.n_genes_by_counts < FLOOR
Q = {"< 500 genes, PV share ≥ 10%": int((lo & hi).sum()), "≥ 500 genes, PV share ≥ 10%": int((~lo & hi).sum()),
     "< 500 genes, PV share < 10%": int((lo & ~hi).sum()), "≥ 500 genes, PV share < 10%": int((~lo & ~hi).sum())}
qw = WB.iloc[:, 7:9].dropna(); qw = dict(zip(qw.iloc[:, 0], qw.iloc[:, 1]))
for k, n in Q.items():
    assert int(qw[k]) == n, k
print("checks: 17,517 cells' PV share and genes detected, mock's 99th percentile (%.3g) and the quadrant counts %s equal the "
      "workbook" % (p99, list(Q.values())))

# ---- page
def log_axis_with_zero(ax, ticks):
    ax.set_yscale("log")
    ax.set_yticks([ZERO] + ticks)
    ax.set_yticklabels(["0"] + [("%f" % t).rstrip("0") for t in ticks])
    ax.yaxis.set_minor_locator(plt.NullLocator())
    # axis break between the zero row and the first decade
    yb = np.sqrt(ZERO * ticks[0]) / 1.6
    for dy in (1.0, 1.45):
        ax.plot([-0.012, 0.012], [yb * dy * 0.92, yb * dy * 1.08], transform=ax.get_yaxis_transform(), color="black",
                lw=0.7, clip_on=False, zorder=6)
    ax.plot([0, 0], [yb * 0.98, yb * 1.47], transform=ax.get_yaxis_transform(), color="white", lw=2.0, clip_on=False, zorder=5)

H = 5.75
fig, ax_in = page(H)
banner(fig, H, "Figure S2 · Ambient viral RNA and the genes-detected floor")
X0, AW = 0.95, 5.9
rng = np.random.default_rng(0)

# A
yA = H - 0.6 - 1.85
axA = ax_in(X0, yA, AW, 1.85)
for i, cnd in enumerate(COND):
    g = cells[cells.condition == cnd]
    jit = rng.uniform(-0.3, 0.3, len(g))
    axA.scatter(i + jit, g.PV_share.clip(lower=ZERO), s=1.0, color=COL[cnd], alpha=0.4, linewidths=0, rasterized=True)
    axA.plot([i - 0.33, i + 0.33], [max(g.PV_share.median(), ZERO)] * 2, color="black", lw=1.5, zorder=4)
axA.axhline(p99, color="black", ls=(0, (2, 2)), lw=0.9)
axA.text(-1.95, p99 * 1.35, "mock, 99th\npercentile", fontsize=8, ha="left", va="bottom", linespacing=1.0)
axA.set_xlim(-2.0, len(COND) - 0.5); axA.set_ylim(5e-7, 1.0)
log_axis_with_zero(axA, [1e-5, 1e-3, 1e-1])
axA.set_xticks(range(len(COND))); axA.set_xticklabels([NAME[x] for x in COND]); axA.tick_params(axis="x", length=0, pad=3)
axA.set_ylabel("PV share of the cell's UMIs")
letter(fig, H, "A", 0.08, H - 0.42)

# B
yB = 0.5
axB = ax_in(X0, yB, AW, 1.95)
for cnd in COND:
    g = cells[cells.condition == cnd]
    axB.scatter(g.n_genes_by_counts, g.PV_share.clip(lower=ZERO), s=1.0, color=COL[cnd], alpha=0.4, linewidths=0,
                rasterized=True, zorder=3 if cnd == "mock" else 2)
dom = cells[hi]
axB.scatter(dom.n_genes_by_counts, dom.PV_share, s=16, facecolors="none", edgecolors="black", linewidths=0.8, zorder=4)
axB.axvline(FLOOR, color="black", ls=(0, (4, 3)), lw=0.9)
axB.axhline(DOM, color="black", ls=(0, (2, 2)), lw=0.8)
axB.set_xscale("log"); axB.set_ylim(5e-7, 3)
log_axis_with_zero(axB, [1e-5, 1e-3, 1e-1])
axB.set_xticks([200, 500, 1000, 2000, 5000, 10000]); axB.set_xticklabels(["200", "500", "1,000", "2,000", "5,000", "10,000"])
axB.xaxis.set_minor_locator(plt.NullLocator())
xl = axB.get_xlim()
for (lw_, hi_), k in (((True, True), "< 500 genes, PV share ≥ 10%"), ((False, True), "≥ 500 genes, PV share ≥ 10%"),
                      ((True, False), "< 500 genes, PV share < 10%"), ((False, False), "≥ 500 genes, PV share < 10%")):
    n = Q[k]
    axB.text(xl[0] * 1.04 if lw_ else xl[1] / 1.04, 2.7 if hi_ else DOM / 1.6, "%s cell%s" % (format(n, ","), "" if n == 1 else "s"),
             ha="left" if lw_ else "right", va="top", fontsize=8, fontweight="bold")     # each at the top of its quadrant
axB.set_xlabel("genes detected per cell"); axB.set_ylabel("PV share of UMIs")
letter(fig, H, "B", 0.08, yB + 1.95 + 0.3)

save(fig, os.path.join(HERE, "Figure S2"))
print("wrote Figure S2.{pdf,svg,png}")
