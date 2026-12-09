#!/usr/bin/env python3
"""Figure S1 at 8 pt with its banner (S1 keeps its number). 2026-11-20, author: every supplement before
tonight's narration. Same panels, words and values as the placed S1 (compose_rg19 -> reletter -> rg28 banners); redrawn in one
page so nothing is scaled after drawing. Layout changes only where 8 pt text needed the room:
  A, E replicate letters under each column and the condition once under each pair (was: rotated sample names)
  B, C pooled median and % of cells above 10% in a labelled strip above each plot (r2; was: rows under the conditions)
  r2: A's key without parentheses and "doublet count" beside the count row; B's title shortened and the
        panel taller; old C and D interleaved as one panel C (each condition: GuHCl, then hydantoin), replicates lowercase;
        old E is D, its bar labelled "24,610 cell barcodes" horizontally.
  E the barcode bar's labels beside it (was: inside, 7.5 pt): Fig 2 D (post-QC % mtRNA per cell by condition and replicate) moves here as C, under B and on B's x grid,
        so each replicate's before-QC (B) and after-QC (C) violins line up; old C, D become D, E. C keeps Fig 2 D's drawing
        (cells as points, replicate a as circles and b as triangles, white violins, 10% line); in S1's conventions it takes
        the a/b letters under each column instead of a replicate key, S1's axis label and "10% QC cutoff". Panels A, B, D, E
        are shorter to make room (page stays 9.0 in).
author 12-04 (in chat): every panel's y axis at one x. A and E start at B-D's 0.88 in (were 0.62), right edges unchanged;
        the axis labels too: each label's axis-side edge set to the leftmost one's (align_ylabels skips add_axes axes).
PANELS (as placed)
  A Scrublet doublet score per cell, per sample (17,517 cells that passed the mtRNA and total-count filter, i.e. what Scrublet
     scored); each sample's own threshold as a dash; predicted doublets as open triangles, their count above the column.
  B This study, before QC: % mitochondrial RNA per cell for the 17,925 cells with one sample tag, per replicate.
  C, D The earlier experiment (6 h), GuHCl and hydantoin arms, same encoding, unfiltered.
  E Cells per sample assigned by sample tag and kept after QC; every cell-associated barcode by tag call.
  ( letters: C is new, the 17,476 analysed cells; the earlier experiment is D; the counts are E.)
SOURCES figure work/scRNA-seq QC/data/supp_scqc_cells.csv, supp_scqc_tags.csv (supp_scrnaseq_qc.py --extract);
         dissertation/claude-bulk-rna-seq/r264_software_versions_20261012/scrublet_thresholds.out.txt;
         dissertation/analysis/analysis-scrna-seq/mt_expt1_vs_expt3_20261021/mt_per_cell_expt1_expt3.csv.gz, mt_summary.csv.
CHECKS every plotted number equals current/Figure S1/data curated for craig/Figure S1 data.xlsx ('A plotted', 'B plotted',
         'C, D plotted', 'E plotted'; counts exactly, medians and percentages to 1e-6) and the pooled medians and % above 10%
         equal mt_summary.csv; each sample's dash separates its Scrublet calls exactly.
OUT Figure S1.{pdf,svg,png} beside this script.
"""
import re
import numpy as np, pandas as pd
from matplotlib.lines import Line2D
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))), "supp 8pt 20261120"))
from supp8 import ms, diss, page, banner, letter, save, HERE, FS_TITLE, plt
import os

QC = ("figure work", "scRNA-seq QC", "data")
cells = pd.read_csv(ms(*QC, "supp_scqc_cells.csv"))
tags = pd.read_csv(ms(*QC, "supp_scqc_tags.csv"))
thrtxt = open(diss("claude-bulk-rna-seq", "r264_software_versions_20261012", "scrublet_thresholds.out.txt"), encoding="utf-8").read()
MT = ("analysis", "analysis-scrna-seq", "mt_expt1_vs_expt3_20261021")
mt = pd.read_csv(diss(*MT, "mt_per_cell_expt1_expt3.csv.gz"))
S = pd.read_csv(diss(*MT, "mt_summary.csv")); S.columns = ["experiment", "inhibitor", "condition"] + list(S.columns[3:])
WB = pd.ExcelFile(ms("current", "Figure S1", "data curated for craig", "Figure S1 data.xlsx"))

COND = ["mock", "30/0", "60/0", "60/30 guhcl", "60/30 medium", "60/60 medium"]
NAME = {"mock": "Mock", "30/0": "30 min", "60/0": "60 min", "60/30 guhcl": "90 min", "60/30 medium": "60 + 30 min",
        "60/60 medium": "60 + 60 min"}
MAGMA6 = ["#000004", "#3B0F70", "#8C2981", "#DE4968", "#FE9F6D", "#FCFDBF"]
COL = dict(zip(COND, reversed(MAGMA6))); COL["mock"] = "#a8a14a"          # A's colours, as placed
FILL3 = dict(zip(COND, reversed(MAGMA6))); FILL3["mock"] = "#b8b88a"      # B's colours, as placed
C1 = ["mock", "PV-UnaG MOI 0.1", "PV-UnaG MOI 1", "PV-WT MOI 1"]
LAB1 = {"mock": "mock", "PV-UnaG MOI 0.1": "PV-UnaG\nMOI 0.1", "PV-UnaG MOI 1": "PV-UnaG\nMOI 1", "PV-WT MOI 1": "PV-WT\nMOI 1"}
FILL1 = {"mock": "#c6dbef", "PV-UnaG MOI 0.1": "#6baed6", "PV-UnaG MOI 1": "#2171b5", "PV-WT MOI 1": "#e6873c"}
INK, CUT, TOL = "#111111", 10.0, 1e-6
E1, E3 = "expt 1 (6 hpi)", "expt 3"
d1, d3 = mt[mt.experiment == E1], mt[mt.experiment == E3]
assert len(d3) == 17925 and d1["sample"].nunique() == 24

# ---------------- checks
# A: per-sample thresholds; each dash separates that sample's calls exactly; counts equal the workbook
THR = {}
for nm, t in re.findall(r"^\s+(\S+)\s+cells \d+ \| threshold (\d\.\d+)", thrtxt, flags=re.M):
    b, r = nm.rsplit("_", 1)
    THR[{"30_0": "30/0", "60_0": "60/0", "60_30_GuHCl": "60/30 guhcl", "60_30_medium": "60/30 medium",
         "60_60_medium": "60/60 medium", "mock": "mock"}[b] + " " + r.lower()] = float(t)
assert set(THR) == set(cells["sample"]) and len(THR) == 12
dub_all = cells.predicted_doublet.astype(str) == "True"
wa = WB.parse("A plotted").set_index("sample")
for s, t in THR.items():
    g = cells[cells["sample"] == s]; dd = dub_all[g.index]
    assert (g.doublet_score[dd] > t).all() and (g.doublet_score[~dd] <= t).all(), s
    show = "%s %s" % (NAME[s[:-2]], s[-1])
    assert abs(wa.loc[show].iloc[0] - t) < 1e-9 and int(wa.loc[show].iloc[2]) == int(dd.sum()), show
assert int((dub_all & (cells.n_genes_by_counts < 500)).sum()) == 0      # the floor removed no flagged cell
print("A: 12 thresholds and 12 doublet counts equal the workbook (%d flagged); each dash separates its sample's calls"
      % int(dub_all.sum()))
# B-D: per replicate and pooled, against the workbook; pooled against mt_summary.csv
def stats(v):
    return len(v), float(np.median(v)), 100.0 * float((v > CUT).mean())
wb_b = WB.parse("B plotted").dropna(subset=["group"]).set_index("group")
REP3 = {"A": "a", "B": "b"}
for c in COND:
    g = d3[d3.condition == c].pct_counts_mt
    for r in ("A", "B"):
        n, m, a = stats(d3[(d3.condition == c) & (d3.replicate == r)].pct_counts_mt.values)
        w = wb_b.loc["%s %s" % (NAME[c], REP3[r])]
        assert n == int(w.cells) and abs(m - w["median %"]) < TOL and abs(a - w["% of cells above 10%"]) < TOL, (c, r)
    n, m, a = stats(g.values); w = wb_b.loc["%s (both samples)" % NAME[c]]
    assert n == int(w.cells) and abs(m - w["median %"]) < TOL and abs(a - w["% of cells above 10%"]) < TOL, c
    s_ = S[(S.experiment == E3) & (S.condition == c)].iloc[0]
    assert abs(round(m, 2) - s_["median"]) < 1e-9 and abs(round(a, 2) - s_.pct_above_10) < 1e-9, c
wb_cd = WB.parse("C, D plotted").dropna(subset=["group"]).set_index("group")
for arm, L in (("GuHCl", "C"), ("hydantoin", "D")):
    for c in C1:
        sub = d1[(d1.inhibitor == arm) & (d1.condition == c)]
        for r in "ABC":
            n, m, a = stats(sub[sub.replicate == r].pct_counts_mt.values)
            w = wb_cd.loc["%s: %s, %s, replicate %s" % (L, arm, c, r)]
            assert n == int(w.cells) and abs(m - w["median %"]) < TOL and abs(a - w["% of cells above 10%"]) < TOL, (arm, c, r)
        n, m, a = stats(sub.pct_counts_mt.values)
        w = wb_cd.loc["%s: %s, %s (all replicates)" % (L, arm, c)]
        assert n == int(w.cells) and abs(m - w["median %"]) < TOL and abs(a - w["% of cells above 10%"]) < TOL, (arm, c)
        s_ = S[(S.experiment == E1) & (S.inhibitor == arm) & (S.condition == c)].iloc[0]
        assert abs(round(m, 2) - s_["median"]) < 1e-9 and abs(round(a, 2) - s_.pct_above_10) < 1e-9, (arm, c)
print("B-D: 12 + 24 replicates and 6 + 8 pooled groups equal the workbook; pooled values equal mt_summary.csv")
# E: assigned and kept per sample; barcodes by call
top = tags.set_index("Category")
n_one, n_multi, n_none, n_zero = [int(top.loc[k, "num_cells"]) for k in
                                  ("1 tag assigned", "More than 1 tag assigned", "No tag assigned", "No tag molecules")]
TOT = n_one + n_multi + n_none + n_zero
per = tags.dropna(subset=["sample"]).set_index("sample").num_cells
smap = {s: s.lower().replace("_", " ").replace("30 0", "30/0").replace("60 0", "60/0").replace("60 30", "60/30")
        .replace("60 60", "60/60") for s in per.index}
kept = cells[cells.n_genes_by_counts >= 500].groupby("sample").size()
assert int(kept.sum()) == 17476
we = WB.parse("E plotted")
wes = we.set_index("sample")
ASSIGNED, KEPT = {}, {}
for s in per.index:
    k = smap[s]; show = "%s %s" % (NAME[k[:-2]], k[-1])
    ASSIGNED[k], KEPT[k] = int(per[s]), int(kept[k])
    assert int(wes.loc[show].iloc[0]) == ASSIGNED[k] and int(wes.loc[show].iloc[1]) == KEPT[k], show
PARTS = [(n_one, "#3B0F70", "one tag"), (n_multi, "#DE4968", "two or more tags"), (n_none + n_zero, "#cccccc", "no tag")]
wbar = we.dropna(subset=["barcodes by tag call"]).set_index("barcodes by tag call")["% of all barcodes"]
for n, _, lab in PARTS:
    assert abs(100 * n / TOT - wbar[lab]) < TOL, lab
print("E: 12 assigned and 12 kept counts and the 3 barcode shares equal the workbook (%s barcodes)" % format(TOT, ","))
#: new C, the analysed cells' % mtRNA (was Fig 2 D); equals Fig 2's curated workbook cell by cell until moves the
# sheet into S1's workbook
post = cells[cells.n_genes_by_counts >= 500].copy()
post["show"] = [NAME[s_[:-2]] + " " + s_[-1] for s_ in post["sample"]]
F2 = pd.read_excel(ms("current", "Figure 02", "data curated for craig", "Figure 2 data.xlsx"), sheet_name="C, D per cell")
F2.columns = ["bc", "sample", "cond", "mt", "pv"]
_m = post.merge(F2, left_on=["barcode", "show"], right_on=["bc", "sample"], how="outer", indicator=True)
assert len(post) == 17476 and (_m._merge == "both").all() and (abs(_m.pct_counts_mt - _m.mt) < 1e-5).all() and (post.pct_counts_mt <= CUT).all()
print("C (RG94): 17,476 analysed cells' %% mtRNA equal Fig 2's workbook cell by cell (max difference %.1e)"
      % abs(_m.pct_counts_mt - _m.mt).max())

# ---------------- page (r2, author 11-20 17:24: A's key; B's title and height; C and D interleaved as one panel; E's bar
# label. The pooled median and % above 10% now sit in a labelled strip above each plot, one column per group.)
H = 9.0                                    # ASM box
HA, HB, HN, HC, HE = 0.85, 1.07, 0.75, 1.07, 0.75   # panel heights, in (N is the new C; was A 1.15, B 1.4, C 1.3, E 1.05).
                                                    # B, D >= 1.06: their 1.06-in axis label must not reach the strip heading
fig, ax_in = page(H)
banner(fig, H, "Figure S1 · scRNA-seq quality control")
X0, AW = 0.62, 6.28
YX = 0.88                                    # author 12-04: every panel's y axis here (B-D need it for the strip's row head)
SAMPLES = [(c, r) for c in COND for r in ("a", "b")]
XS = {(c, r): i + (-0.21 if r == "a" else 0.21) for i, c in enumerate(COND) for r in ("a", "b")}

def pair_axis(ax):
    ax.set_xlim(-0.5, len(COND) - 0.5)
    ax.set_xticks([XS[k] for k in SAMPLES]); ax.set_xticklabels([r for _, r in SAMPLES])
    ax.tick_params(axis="x", length=0, pad=2)
    for i, c in enumerate(COND):
        ax.text(i, -0.2 / (ax.get_position().height * H), NAME[c], transform=ax.get_xaxis_transform(), ha="center", va="top",
                fontsize=8)                            #: offsets in inches, so shorter panels keep the spacing

def strip(ax, groups, gap_in=0.04):
    """% of cells above 10% mtRNA, one number per group, in one labelled row just above the plot (r3, author: the median is
    drawn, so this is the only number the panel needs)."""
    tr = ax.get_xaxis_transform(); h = ax.get_position().height * H
    y = 1 + gap_in / h
    ax.text(-0.012, y, "cells with\n> 10% mtRNA", transform=ax.transAxes, ha="right", va="bottom", fontsize=8,
            color="#444444", linespacing=1.0)
    for xc, v in groups:
        ax.text(xc, y, "%.1f%%" % stats(v)[2], transform=tr, ha="center", va="bottom", fontsize=8)

# A ------------------------------------------------------------------------------------------------
AWA = 5.52                                  # narrower: "doublet count" labels the count row at the right
yA = H - 0.75 - HA
axA = ax_in(YX, yA, AWA - (YX - X0), HA)    # right edge unchanged
rng = np.random.default_rng(0)
for i, c in enumerate(COND):
    for r in ("a", "b"):
        g = cells[cells["sample"] == "%s %s" % (c, r)]; x0 = XS[(c, r)]
        dd = (g.predicted_doublet.astype(str) == "True").values
        jit = rng.uniform(-0.15, 0.15, len(g))
        axA.scatter(x0 + jit[~dd], g.doublet_score[~dd], s=0.6, color=COL[c], alpha=0.35, linewidths=0, rasterized=True)
        axA.scatter(x0 + jit[dd], g.doublet_score[dd], s=5, marker="^", facecolors="none", edgecolors="black", linewidths=0.45)
        axA.plot([x0 - 0.19, x0 + 0.19], [THR["%s %s" % (c, r)]] * 2, color="black", lw=1.1, solid_capstyle="butt", zorder=4)
        axA.text(x0, 0.79, str(int(dd.sum())), ha="center", va="bottom", fontsize=8)
axA.text(1.012, 0.79, "doublet count", transform=axA.get_yaxis_transform(), ha="left", va="bottom", fontsize=8)
axA.set_ylim(-0.02, 0.95); axA.set_yticks([0, 0.2, 0.4, 0.6, 0.8]); axA.set_ylabel("Scrublet doublet score")
pair_axis(axA)
axA.legend(handles=[Line2D([], [], color="black", lw=1.1, label="per-replicate threshold"),
                    Line2D([], [], marker="^", ls="none", ms=4.5, mfc="none", mec="black", mew=0.6, label="predicted doublet")],
           loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=2, frameon=False, borderaxespad=0.1, handlelength=1.4,
           handletextpad=0.4, columnspacing=1.4)
letter(fig, H, "A", 0.08, H - 0.42)

# B ------------------------------------------------------------------------------------------------
def body(ax, v, x, fill, w=0.86):
    p = ax.violinplot([v], positions=[x], widths=w, showextrema=False, points=300, bw_method=0.25)
    for b in p["bodies"]:
        b.set_facecolor(fill); b.set_edgecolor("none"); b.set_alpha(1)
    m = np.median(v)
    ax.hlines(m, x - 0.3, x + 0.3, color=INK, lw=3.0, zorder=4)
    ax.hlines(m, x - 0.27, x + 0.27, color="white", lw=1.4, zorder=5)

def mt_axis(ax, xmax):
    ax.axhline(CUT, color=INK, ls=(0, (4, 3)), lw=0.8, zorder=3)
    ax.set_ylim(0, 32); ax.set_yticks([0, 10, 20, 30]); ax.set_xlim(-0.7, xmax)
    ax.tick_params(axis="x", length=0, pad=2)
    ax.set_ylabel("% mitochondrial RNA\nper cell")

XS0, SW = 0.88, 6.02                         # B and C: room left of the axes for the strip's row head
yB = yA - (HB + 0.9)
axB = ax_in(XS0, yB, SW, HB)
GAP3 = 2.6
for g, cond in enumerate(COND):
    for r, rep in enumerate("AB"):
        body(axB, d3[(d3.condition == cond) & (d3.replicate == rep)].pct_counts_mt.values, g * GAP3 + r, FILL3[cond])
    axB.text(g * GAP3 + 0.5, -0.21 / HB, NAME[cond], transform=axB.get_xaxis_transform(), ha="center", va="top", fontsize=8)
axB.set_xticks([g * GAP3 + r for g in range(len(COND)) for r in range(2)]); axB.set_xticklabels(["a", "b"] * len(COND))
mt_axis(axB, (len(COND) - 1) * GAP3 + 1.7)
strip(axB, [(g * GAP3 + 0.5, d3[d3.condition == c].pct_counts_mt.values) for g, c in enumerate(COND)])
letter(fig, H, "B", 0.08, yB + HB + 0.42)   # +0.06 (11-20): clear of the strip heading below

# C: the earlier experiment, GuHCl and hydantoin side by side for each condition --------------------
# C (was Fig 2 D): the analysed cells, on B's x grid -------------------------------------------
yN = yB - (HN + 0.45)
axN = ax_in(XS0, yN, SW, HN)
rngN = np.random.default_rng(0)
DOT2 = dict(zip(COND, ["#c9c47a", "#FE9F6D", "#DE4968", "#8C2981", "#3B0F70", "#000004"]))   # Fig 2 D's point colours
for g, cond in enumerate(COND):
    for r, (rep, mk) in enumerate((("a", "o"), ("b", "^"))):
        v = post.pct_counts_mt[post["sample"] == "%s %s" % (cond, rep)].values
        x = g * GAP3 + r
        axN.scatter(x + rngN.uniform(-0.33, 0.33, len(v)), v, s=1.2, marker=mk, facecolors="none", edgecolors=DOT2[cond],
                    linewidths=0.3, alpha=0.6, rasterized=True, zorder=1)
        pv_ = axN.violinplot([v], positions=[x], widths=0.85, showextrema=False, points=200)
        for b_ in pv_["bodies"]:
            b_.set_facecolor("white"); b_.set_alpha(0.85); b_.set_edgecolor("black"); b_.set_linewidth(0.7); b_.set_zorder(2)
    axN.text(g * GAP3 + 0.5, -0.21 / HN, NAME[cond], transform=axN.get_xaxis_transform(), ha="center", va="top", fontsize=8)
axN.set_xticks([g * GAP3 + r for g in range(len(COND)) for r in range(2)]); axN.set_xticklabels(["a", "b"] * len(COND))
axN.tick_params(axis="x", length=0, pad=2)
axN.axhline(CUT, color=INK, ls=(0, (4, 3)), lw=0.8, zorder=3)
axN.set_xlim(-0.7, (len(COND) - 1) * GAP3 + 1.7); axN.set_ylim(0, 10.6); axN.set_yticks([0, 5, 10])
axN.set_ylabel("% mitochondrial RNA\nper cell")
axN.text(-0.55, CUT + 0.25, "10% QC cutoff", fontsize=8, color=INK, va="bottom")
letter(fig, H, "C", 0.08, yN + HN + 0.2)

# D (was C): the earlier experiment, GuHCl and hydantoin side by side for each condition --------------
yC = yN - (HC + 0.9)
axC = ax_in(XS0, yC, SW, HC)
ARMX, CONDX = 3.6, 8.0                        # replicate block offsets: hydantoin after GuHCl; next condition
grp = []
for g, cond in enumerate(C1):
    for d, arm in enumerate(("GuHCl", "hydantoin")):
        sub = d1[(d1.inhibitor == arm) & (d1.condition == cond)]
        x0 = g * CONDX + d * ARMX
        for r, rep in enumerate("ABC"):
            body(axC, sub[sub.replicate == rep].pct_counts_mt.values, x0 + r, FILL1[cond])
        grp.append((x0 + 1, sub.pct_counts_mt.values))
        axC.text(x0 + 1, -0.21 / HC, arm, transform=axC.get_xaxis_transform(), ha="center", va="top", fontsize=8)
    xm = g * CONDX + (ARMX + 2) / 2
    axC.text(xm, -0.40 / HC, LAB1[cond].replace("\n", " "), transform=axC.get_xaxis_transform(), ha="center", va="top", fontsize=8)
    if g: axC.axvline(g * CONDX - (CONDX - ARMX - 2) / 2, color="#bbbbbb", lw=0.6, zorder=0)
axC.set_xticks([g * CONDX + d * ARMX + r for g in range(4) for d in range(2) for r in range(3)])
axC.set_xticklabels(list("abc") * 8)
mt_axis(axC, 3 * CONDX + ARMX + 2.7)
strip(axC, grp)
axC.text(-0.55, CUT + 0.6, "10% QC cutoff", fontsize=8, color=INK, va="bottom")
letter(fig, H, "D", 0.08, yC + HC + 0.42)   # +0.06 (11-20): clear of the strip heading below

# E (was D; before that, E) ------------------------------------------------------------------------------------------
yE = yC - (HE + 1.05)
EW = 4.55
assert yE >= 0.45 - 1e-9, yE          #: 0.45 (was 0.5)
print("E bottom at %.2f in" % yE)
axE = ax_in(YX, yE, EW - (YX - X0), HE)     # right edge unchanged
xa = np.array([XS[k] for k in SAMPLES])
axE.bar(xa - 0.085, [ASSIGNED["%s %s" % k] for k in SAMPLES], width=0.16, color="#9e9e9e", label="assigned by sample tag")
axE.bar(xa + 0.085, [KEPT["%s %s" % k] for k in SAMPLES], width=0.16, color="#3B0F70", label="kept after QC")
axE.set_ylabel("cells"); axE.set_ylim(0, 2200); axE.set_yticks([0, 500, 1000, 1500, 2000])
axE.set_yticklabels(["0", "500", "1,000", "1,500", "2,000"])
pair_axis(axE)
axE.legend(loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2, frameon=False, borderaxespad=0.1, handlelength=1.2,
           columnspacing=1.4)
letter(fig, H, "E", 0.08, yE + HE + 0.36)
EX2 = X0 + EW + 0.75
axE2 = ax_in(EX2, yE, 0.25, HE)
b = 0
for n, colr, lab in PARTS:
    h = 100 * n / TOT
    axE2.bar(0, h, bottom=b, color=colr, width=1.0)
    ytxt = 104 if lab == "no tag" else b + h / 2                  # 7 % of the bar: its label sits just above its slice
    axE2.text(0.62, ytxt, {"one tag": "one tag\n%.1f%%", "two or more tags": "two or more\ntags, %.1f%%",
                           "no tag": "no tag, %.1f%%"}[lab] % h, ha="left", va="center", fontsize=8, linespacing=1.05)
    b += h
axE2.set_xlim(-0.5, 0.5); axE2.set_xticks([]); axE2.set_ylim(0, 100); axE2.set_yticks([0, 50, 100])
axE2.set_yticklabels(["0%", "50%", "100%"])
axE2.spines["bottom"].set_visible(False)
axE2.text(0.5, -0.1, "%s cell\nbarcodes" % format(TOT, ","), transform=axE2.transAxes, ha="center", va="top", fontsize=8,
          linespacing=1.05)                                # the bar's total, under it like the conditions under the left plot

_r = fig.canvas.get_renderer(); fig.canvas.draw()
_LX = min(a.yaxis.label.get_window_extent(_r).x1 / fig.dpi for a in (axA, axB, axN, axC, axE))
for a in (axA, axB, axN, axC, axE):
    p_ = a.get_position(); a.yaxis.set_label_coords((_LX / 7.0 - p_.x0) / p_.width, 0.5)
fig.canvas.draw()
assert max(a.yaxis.label.get_window_extent(_r).x1 / fig.dpi for a in (axA, axB, axN, axC, axE)) - _LX < 0.005, "y labels not aligned"
print("y axes at %.2f in; y labels end at %.2f in" % (YX, _LX))
assert len({round(a.get_position().x0 * 7.0, 4) for a in (axA, axB, axN, axC, axE)}) == 1, "y axes not at one x"
save(fig, os.path.join(os.path.dirname(os.path.abspath(__file__)), "Figure S1"))  # beside this script, not beside supp8.py
print("wrote Figure S1.{pdf,svg,png}")
