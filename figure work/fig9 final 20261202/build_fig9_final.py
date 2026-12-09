#!/usr/bin/env python3
"""Figure 9, final (collaborator via author 12-02). 2026-12-02.

A-D from the A-H page (figure work/fig9 two versions 20261201/build_fig9_AH.py), E-F from the placed A-F page
(figure work/fig9 rebuild 20261119/build_fig9.py); A-F's C, D (PV-UnaG, PV-miRFP) and A-H's G, H are dropped.
  A, B FOS, EGR1 -- RT-qPCR, PV-WT, three experiments: a point per experiment, line = mean; Mock a point at 0.
        Titled "RT-qPCR" ("PV-WT" alone is not descriptive; the inoculum goes in the legend).
  C, D FOS, EGR1 -- bulk RNA-seq (batch-corrected), titles as on the A-H page.
  E 60-min induction, PV-WT, three experiments: points, mean and 95% t interval, one-sample t against zero;
        a star over each p below 0.05 (as placed).
  F paired PVR KO - WT difference at 60 min, paired t (as placed).
author 12-02: every point a circle (no per-experiment shapes, no experiment names in the keys); A, B keep their mean lines.
One y label for A, B and E (A-H's wording). WT black, filled; PVR KO orange, open.
Values (nothing typed in):
  RT-qPCR (A, B, E, F) current/Figure 09/data curated for craig/RT-qPCR/Figure 9 - RT-qPCR curated.xlsx, 'as plotted'
                        (each cell line's pooled mock Ct - infected mean Ct, full precision)
  bulk RNA-seq (C, D) figure work/fig9 concordance 30-60-90 20261030.csv (2 dp, as on the A-H page)
Checks, before drawing: every value at 2 dp equals 'Figure 9 - plotted data.xlsx' sheet 'plotted values' (RT-qPCR and
bulk rows); the PV-WT means equal its sheet 'A, B means' within 0.005; the six p values equal the RT-qPCR workbook's
'statistics' sheet to 1e-9; the CSV's PV-WT RT-qPCR rows equal the workbook within 0.005 (one source per data type).
Gates (supp8.save): page 7.0 x <= 9.0 in; every text >= 8 pt, on the page, no two texts overlapping; Arial only.
Writes 'Figure 9.{pdf,svg,png}' beside this script.
"""
import os, sys
import numpy as np, pandas as pd
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__)); FW = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(FW, "supp 8pt 20261120"))
from supp8 import page, banner, letter, save, it, plt, ms, ms_either
from matplotlib.lines import Line2D

F9 = ms("current", "Figure 10", "data curated for craig")   #: Figure 9 -> 10
RTQ = ms_either("current", "Figure 10", "data curated for craig", "RT-qPCR", names=("Figure 10 - RT-qPCR curated.xlsx", "Figure 9 - RT-qPCR curated.xlsx"))   #
PLT = ms_either("current", "Figure 10", "data curated for craig", "plotted values", names=("Figure 10 - plotted data.xlsx", "Figure 9 - plotted data.xlsx"))
GENES, TIMES = ["FOS", "EGR1"], [30, 60, 90]
EXP = ["expt. 1", "expt. 2", "expt. 3"]
COL = {"WT": "#000000", "KO": "#D55E00"}; LS = {"WT": "-", "KO": "--"}; NAME = {"WT": "WT", "KO": "PVR KO"}
YQ = "induction vs own mock\n(mock Ct − sample Ct)"
MS_ = 4.4

# ------------------------------------------------------------------ values and checks
rt = pd.read_excel(RTQ, sheet_name="as plotted")
rt = rt.rename(columns={"cell line": "cells", "time (min)": "t", "value = pooled mock Ct − infected Ct": "v"})
rt["cells"] = rt.cells.replace({"PVR KO": "KO"})
def val(e, vir, g, c, t):
    r = rt[(rt.experiment == e) & (rt.virus == vir) & (rt.gene == g) & (rt.cells == c) & (rt.t == t)]
    assert len(r) == 1, (e, vir, g, c, t, len(r)); return float(r.v.iloc[0])
M = {(g, c, t): [val(e, "PV-WT", g, c, t) for e in EXP] for g in GENES for c in ("WT", "KO") for t in TIMES}
BK = pd.read_csv(ms("figure work", "fig9 concordance 30-60-90 20261030.csv")); assert len(BK) == 24
TR = {"Trial 2 (H/I), P2": "expt. 1", "Trial 3 (J/K), P2": "expt. 2", "Trial 4 (L), P2": "expt. 3"}
n = 0
for _, x in BK[BK.expt.isin(TR) & (BK.virus == "PV-WT")].iterrows():
    for t in TIMES:
        assert abs(x["v%d" % t] - val(TR[x.expt], "PV-WT", x.gene, "KO" if x.cell == "PVR KO" else "WT", t)) < 0.005; n += 1
assert n == 36
B = {(g, c): [float(BK[(BK.expt == "Bulk RNA-seq (corrected)") & (BK.gene == g) & (BK.cell == NAME[c])].iloc[0]["v%d" % t])
              for t in TIMES] for g in GENES for c in ("WT", "KO")}
pv = pd.read_excel(PLT, sheet_name="plotted values").dropna(subset=["gene"])
nr = nb = 0
for _, r in pv.iterrows():
    c = "KO" if r.cells == "PVR KO" else "WT"
    for k, t in enumerate(TIMES):
        if r.experiment == "bulk RNA-seq":
            assert abs(B[(r.gene, c)][k] - r["%d min" % t]) < 1e-9, (r.gene, c, t); nb += 1
        elif r.virus == "PV-WT":
            assert abs(round(val(r.experiment.replace("RT-qPCR, ", ""), "PV-WT", r.gene, c, t), 2) - r["%d min" % t]) < 1e-9; nr += 1
assert nr == 36 and nb == 12, (nr, nb)
mn = pd.read_excel(PLT, sheet_name="A, B means")
for _, r in mn.iterrows():
    for t in TIMES:
        assert abs(np.mean(M[(r.gene, "KO" if r.cells == "PVR KO" else "WT", t)]) - r["%d min" % t]) < 0.005
st = pd.read_excel(RTQ, sheet_name="statistics", header=None)
P1, P2 = {}, {}
for g in GENES:
    for c, cl in (("WT", "WT"), ("KO", "PVR KO")):
        P1[(g, c)] = stats.ttest_1samp(M[(g, c, 60)], 0).pvalue
        assert abs(P1[(g, c)] - float(st[(st[0] == g) & (st[1] == cl)].iloc[0][10])) < 1e-9, (g, c)
    d = np.array(M[(g, "KO", 60)]) - np.array(M[(g, "WT", 60)]); P2[g] = stats.ttest_1samp(d, 0).pvalue
    row = st[(st[0] == g) & st[1].apply(lambda v: isinstance(v, float))]
    assert any(abs(P2[g] - float(v)) < 1e-9 for v in row.iloc[0].values if isinstance(v, (int, float)) and not pd.isna(v)), g
print("checks: %d RT-qPCR and %d bulk values equal 'plotted values' (2 dp); means equal 'A, B means'; CSV RT-qPCR = workbook; "
      "p values equal 'statistics': %s; paired %s" % (nr, nb, ", ".join("%s %s %.3f" % (g, c, p) for (g, c), p in P1.items()),
                                                       ", ".join("%s %.2f" % (g, p) for g, p in P2.items())))

# ------------------------------------------------------------------ page
H = 8.75
fig, ax_in = page(H)
AX = lambda x, top, w, h: ax_in(x, H - top - h, w, h)              # top measured from the page top
banner(fig, H, "Figure 10 · PVR is not required for " + it("FOS") + " and " + it("EGR1") + " induction")
def tc(ax, ylab):
    ax.set_xticks([0, 30, 60, 90]); ax.set_xticklabels(["Mock", "30", "60", "90"]); ax.set_xlim(-10, 100); ax.set_ylim(-0.5, 6.4)
    ax.set_xlabel("time after inoculation (min)", labelpad=2); ax.set_ylabel(ylab, labelpad=3)
def dot(ax, x, y, c, ms=MS_, **kw):
    ax.plot(x, y, ls="none", marker="o", ms=ms, mfc=COL[c] if c == "WT" else "white", mec=COL[c], **kw)

# A, B: RT-qPCR time courses; one key row above them
TOPA, HA, WA = 0.78, 1.85, 2.55
fig.legend(handles=[Line2D([], [], color=COL[c], ls=LS[c], lw=1.4, label="%s, mean" % NAME[c]) for c in ("WT", "KO")],
           frameon=False, ncol=2, loc="upper left", bbox_to_anchor=(0.85 / 7.0, 1 - 0.40 / H), borderaxespad=0,
           columnspacing=1.6, handlelength=2.6, handletextpad=0.5)          # lines only, as on the A-H page
for gi, g in enumerate(GENES):
    x0 = 0.85 + gi * 3.45
    ax = AX(x0, TOPA, WA, HA); letter(fig, H, "AB"[gi], x0 - 0.78, H - TOPA + 0.24)
    for c in ("WT", "KO"):
        off = -2 if c == "WT" else 2
        for i in range(3):
            dot(ax, [30 + off, 60 + off, 90 + off], [M[(g, c, t)][i] for t in TIMES], c, alpha=0.85)
        ax.plot([0] + TIMES, [0] + [np.mean(M[(g, c, t)]) for t in TIMES], color=COL[c], ls=LS[c], lw=1.4)
        dot(ax, [0], [0], c, ms=MS_ + 0.6, zorder=4)
    tc(ax, YQ); ax.set_title(it(g) + " — RT-qPCR", loc="left", pad=4)

# C, D: bulk RNA-seq; WT / PVR KO key inside, upper left
TOPC, HC = TOPA + HA + 0.78, 1.75
for gi, g in enumerate(GENES):
    x0 = 0.85 + gi * 3.45
    ax = AX(x0, TOPC, WA, HC); letter(fig, H, "CD"[gi], x0 - 0.78, H - TOPC + 0.24)
    for c in ("WT", "KO"):
        ax.plot([0] + TIMES, [0] + B[(g, c)], color=COL[c], ls=LS[c], lw=1.2, marker="o", ms=MS_,
                mfc=COL[c] if c == "WT" else "white", mec=COL[c])
    tc(ax, "log2 fold change\nvs untreated"); ax.set_title(it(g) + " — bulk RNA-seq", loc="left", pad=4)
    ax.legend(handles=[Line2D([], [], color=COL[c], ls=LS[c], lw=1.2, marker="o", ms=MS_, mfc=COL[c] if c == "WT" else "white",
                              mec=COL[c], label=NAME[c]) for c in ("WT", "KO")],
              frameon=False, loc="upper left", borderaxespad=0.2, handlelength=2.2)

# E: 60-min induction; F: genotype difference; key column right
TOPE, HE = TOPC + HC + 0.85, 2.0
tcrit = stats.t.ppf(0.975, 2)
ax = AX(0.85, TOPE, 3.0, HE); letter(fig, H, "E", 0.07, H - TOPE + 0.24)
XE = [("FOS", "WT"), ("FOS", "KO"), ("EGR1", "WT"), ("EGR1", "KO")]
for j, (g, c) in enumerate(XE):
    x = M[(g, c, 60)]
    for i in range(3):
        dot(ax, [j + 0.16 + 0.07 * (i - 1)], [x[i]], c, ms=4.2, zorder=3)
    m, se = np.mean(x), np.std(x, ddof=1) / np.sqrt(3)
    ax.errorbar(j - 0.12, m, yerr=tcrit * se, fmt="D", ms=4.5, color=COL[c], mfc=COL[c], capsize=2.5, lw=1.0, zorder=4)
    ax.text(j, 7.35, "p = %.3f" % P1[(g, c)], ha="center", fontsize=8)
    if P1[(g, c)] < 0.05:
        ax.text(j, 7.95, "*", ha="center", va="bottom", fontsize=11)
ax.axhline(0, color="0.55", lw=0.6, ls=(0, (3, 2)), zorder=0)
ax.set_xlim(-0.55, 3.55); ax.set_ylim(-0.6, 8.6); ax.set_yticks(range(0, 8))
ax.set_xticks(range(4)); ax.set_xticklabels([it(g) + "\n" + NAME[c] for g, c in XE]); ax.tick_params(axis="x", length=0)
ax.set_ylabel(YQ, labelpad=3); ax.set_title("RT-qPCR, 60 min", loc="left", pad=4)   # author 12-02 20:25: as A, B (inoculum in the legend)
ax = AX(4.55, TOPE, 1.38, HE); letter(fig, H, "F", 3.85, H - TOPE + 0.24)
for j, g in enumerate(GENES):
    d = np.array(M[(g, "KO", 60)]) - np.array(M[(g, "WT", 60)])
    for i in range(3):
        ax.plot([j + 0.16 + 0.07 * (i - 1)], [d[i]], ls="none", marker="o", ms=4.2, mfc="white", mec="0.25", zorder=3)
    m, se = d.mean(), d.std(ddof=1) / np.sqrt(3)
    ax.errorbar(j - 0.12, m, yerr=tcrit * se, fmt="D", ms=4.5, color="0.15", capsize=2.5, lw=1.0, zorder=4)
    ax.text(j, 5.35, "p = %.2f" % P2[g], ha="center", fontsize=8)
ax.axhline(0, color="0.55", lw=0.6, ls=(0, (3, 2)), zorder=0)
ax.set_xlim(-0.6, 1.6); ax.set_ylim(-2.5, 5.9); ax.set_yticks(range(-2, 6))
ax.set_xticks(range(2)); ax.set_xticklabels([it(g) for g in GENES]); ax.tick_params(axis="x", length=0)
ax.set_ylabel("PVR KO − WT at 60 min", labelpad=3); ax.set_title("genotype difference, 60 min", loc="left", pad=4)
fig.legend(handles=[Line2D([], [], ls="none", marker="o", ms=4.2, mfc="white", mec="0.35", label="one\nexperiment"),
                    Line2D([], [], color="0.15", lw=1.0, marker="D", ms=4.5, label="mean,\n95% CI")],
           frameon=False, loc="upper left", bbox_to_anchor=(6.05 / 7.0, 1 - (TOPE + 0.1) / H), borderaxespad=0, handlelength=1.6)

# fig.legend texts are not in supp8's overlap list; check them here against every other text, same rule
fig.canvas.draw(); rr = fig.canvas.get_renderer()
legs = [t for L in fig.legends for t in L.get_texts()]
others = list(fig.texts) + [t for a in fig.axes for t in [a.title, a._left_title, a.xaxis.label, a.yaxis.label] + list(a.texts)
                            + list(a.get_xticklabels()) + list(a.get_yticklabels()) if t.get_text().strip()]
for lt in legs:
    b = lt.get_window_extent(rr)
    assert 0 <= b.x0 and b.x1 <= fig.bbox.x1 and 0 <= b.y0 and b.y1 <= fig.bbox.y1, ("key text off the page", lt.get_text())
    for o in others + [x for x in legs if x is not lt]:
        c = o.get_window_extent(rr)
        assert not (min(b.x1, c.x1) - 1 > max(b.x0, c.x0) + 1 and min(b.y1, c.y1) - 1 > max(b.y0, c.y0) + 1), ("key overlaps", lt.get_text(), o.get_text())
print("check: %d key texts on the page and clear of all other text" % len(legs))
save(fig, os.path.join(HERE, "Figure 10"))
