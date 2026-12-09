#!/usr/bin/env python3
"""Fig X and Fig SX, version 1 (6 h pseudobulk) and version 2 (all AUC) (brief claude/fig-x-table-x-brief-2026-12-01.md).
 2026-12-01. collaborator's mock-ups (from collaborator and collaborator/Table_X_and_Fig_X 20261201/) in house style at >= 8 pt.

Fig X A panel genes x cells, binned UMIs per 10,000 host UMIs; cells ordered within each replicate by panel genes
           detected (most at left); genes by Table X's function groups. Two blocks, as collaborator's.
        B panel score per cell by collection (median bar): near zero, and the full range.
        C 6 h cells against captured PV RNA: i score (every cell); ii fraction of the panel detected, on 's down-sampled
           values (each cell thinned to 840 host UMIs) per. Layout A-C chosen by author (12-01).
Fig SX A score against PV RNA, every collection; B fraction detected against PV RNA, down-sampled. Spearman rho
        printed (B: on the down-sampled values).
Added to collaborator's design: the 6 h mock cells (993 + 1,451), from 's per-cell table.: v2 only, plain names (Figure X, Figure SX). C and Fig SX at full depth, every cell, coloured by
host UMIs (log scale), with rho and partial rho.
(Superseded: 's down-sampled fraction panels.)
// (12-02): PV axis labels every decade, to the next decade above the largest value plotted, with a 0 tick only
where a plotted cell has zero PV RNA; Fig SX drops the 6 h mock (five collections); rho from 's rg73 table.
v2 is depth-matched at 6 h: 67 genes. The first, unmatched v2 is superseded.
Values (nothing typed in): analysis/analysis-scrna-seq/rg61_fig_x_20261201/ --
  rg61_membership_v{1,2}_*.csv (panel = member genes), rg61_per_cell_fig_x.csv.gz (UMIs, host UMIs, PV UMIs, score),
  rg61_rho_vs_pv.csv (rho). Gene groups: craig_table_x.csv; v2's two new genes placed as in Fig 8's groups
  (APAF1, BCL2L11, MLKL cell death; TNFAIP3 inflammation) -- 's assignment, flagged for author.
Checks: per-cell score recomputed from the UMIs for every cell equals 's to its 6 significant figures; rho recomputed equals the CSV.
A is drawn one column per cell. Fraction panels carry display-only vertical jitter within +-1/(2 x panel size)
(C ii; Fig SX B too, for the same stripes).
author 12-04 (in discussion): B shows graphically that the left plot is a zoom of the right one, instead of the two plot titles: the
zoomed range (score 0-0.06) is a grey band on the right plot, the left plot has the same grey ground, and two grey lines join
them. The right plot's y axis moves to its right side so those lines cross no tick labels; the gap between the plots narrows.
author 12-05 (in discussion): B a little taller, to match C: B's plots now reach from C i's top down to where B's tick labels end
level with C ii's (1.70 in tall; was 1.3).
Gates (supp8.save). Writes beside this script; nothing in figures/.
"""
import os, sys
import numpy as np, pandas as pd
from scipy.stats import spearmanr
HERE = os.path.dirname(os.path.abspath(__file__)); FW = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(FW, "supp 8pt 20261120"))
from supp8 import page, banner, letter, save, it, plt, ms
from matplotlib.colors import ListedColormap, LinearSegmentedColormap, LogNorm, to_rgb
from matplotlib.patches import Rectangle, ConnectionPatch

RG = ms("analysis", "analysis-scrna-seq", "rg61_fig_x_20261201")
P = pd.read_csv(os.path.join(RG, "rg61_per_cell_fig_x.csv.gz"))
RHO = pd.read_csv(ms("analysis", "analysis-scrna-seq", "rg73_fig_x_full_depth_20261202", "rg73_rho_full_depth.csv"))   #
RHO = RHO.rename(columns={"partial_rho_host_umis_held": "partial_rho_host_controlled"})
TX = pd.read_csv(os.path.join(RG, "craig_table_x.csv"))
MEM = {v: pd.read_csv(os.path.join(RG, f)) for v, f in (("v1", "rg61_membership_v1_6h_pseudobulk.csv"), ("v2", "rg61_membership_v2_all_auc.csv"))}
NAME = {"v1": "v1 - 6 h pseudobulk", "v2": "v2 - all AUC"}
#: v2 only; C and Fig SX on full-depth values, every cell, points coloured by host UMIs
# (one sequential hue, log scale), rho and partial rho (host UMIs held constant) printed.
UMICMAP = LinearSegmentedColormap.from_list("umis", ["#c6dbef", "#6baed6", "#2171b5", "#08306b"])
UMINORM = LogNorm(vmin=1000, vmax=40000)                 # cells outside are drawn at the end colours
def rho_pair(v, c, measure):
    r = RHO[(RHO.version == v) & (RHO.collection == c) & (RHO.measure == measure)].iloc[0]
    return r.rho, r.partial_rho_host_controlled
def rho_txt(v, c, measure, sep="\n"):
    a, b = rho_pair(v, c, measure)
    return ("ρ = %+.3f" % a + sep + "partial ρ = %+.3f" % b).replace("-", "−")
def umi_bar(fig, H, x, y, w):
    """Horizontal colour bar for host UMIs (inches from the page bottom-left)."""
    cax = fig.add_axes([x / 7.0, y / H, w / 7.0, 0.09 / H])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=UMINORM, cmap=UMICMAP), cax=cax, orientation="horizontal",
                      ticks=[1000, 3000, 10000, 30000])
    cb.ax.set_xticklabels(["1,000", "3,000", "10,000", "30,000"]); cb.ax.tick_params(length=2, pad=1)
    cb.outline.set_linewidth(0.4); cb.ax.minorticks_off()
    fig.text((x - 0.06) / 7.0, (y + 0.045) / H, "host UMIs per cell", fontsize=8, ha="right", va="center")
    return cb

ORDER = ["Mock", "60", "60+30", "60+60", "6 h mock", "6 h"]
LAB = {"Mock": "Mock", "60": "60 min", "60+30": "60+30", "60+60": "60+60", "6 h mock": "6 h mock", "6 h": "6 h"}
def tint(c, f): r = np.array(to_rgb(c)); return tuple(r + (1 - r) * f)
CC = {"Mock": "#FCFDBF", "60": "#DE4968", "60+30": "#3B0F70", "60+60": "#000004", "6 h": "#1a9850"}
CC["6 h mock"] = tint(CC["6 h"], 0.6)                      # as Fig 6's 6 h mock
assert list(P.collection.unique()) == ORDER or set(P.collection) == set(ORDER)
GROUPS = ["Immediate early response", "Sterol synthesis and feedback", "Other lipid synthesis, transport and signaling",
          "Interferon and inflammation", "Integrated stress response", "ER protein folding and stress",
          "Redox defense and heat shock", "DNA damage and cell cycle arrest", "Cell death and susceptibility", "Autophagy",
          "Ion transport"]
GRP = dict(zip(TX.gene, TX.group)); GRP.update({"BCL2L11": "Cell death and susceptibility", "APAF1": "Cell death and susceptibility", "MLKL": "Cell death and susceptibility",
            "TNFAIP3": "Interferon and inflammation"})        # not in collaborator's table: Fig 8's groups
IEG = ["FOS", "JUN", "EGR1", "IER2"]

def panel(v):
    m = MEM[v][MEM[v].member]
    shown = dict(zip(m.gene, m.symbol_in_craig_tables.fillna(m.gene)))       # data symbol -> printed (TMEM30A -> CDC50A)
    key = lambda g: (GROUPS.index(GRP[shown[g]]), IEG.index(g) if g in IEG else 99, shown[g])
    genes = sorted(shown, key=key)
    return genes, shown

# ---- checks: 's per-cell score from the UMIs (score = sum_g r_g / sum_g max r_g; r = UMIs per 10,000 host UMIs over
# the matched mock's mean); rho from the CSV
for v in ("v1", "v2"):
    genes, _ = panel(v)
    assert int(P["genes_detected_" + v].max()) <= len(genes)
    assert np.array_equal(P["genes_detected_" + v].values, (P[genes].values >= 1).sum(axis=1)), v
    x = P[genes].values / P.host_umis.values[:, None] * 1e4
    ref = P.collection.map({c: ("6 h mock" if c.startswith("6 h") else "Mock") for c in ORDER}).values
    mm = {r: x[P.collection.values == r].mean(axis=0) for r in ("Mock", "6 h mock")}
    rr = x / np.vstack([mm[r] for r in ref])
    assert np.allclose(rr.sum(axis=1) / rr.max(axis=0).sum(), P["score_" + v].values, rtol=1e-5, atol=1e-9), v   # the CSV keeps 6 significant figures
    for c in ORDER:
        s = P[P.collection == c]; r = RHO[(RHO.version == v) & (RHO.collection == c) & (RHO.measure == "score")].rho.iloc[0]
        assert abs(spearmanr(s["score_" + v], s.pv_umis).correlation - r) < 5e-5, (v, c)
        for meas in ("score", "fraction"):
            a, b = rho_pair(v, c, meas)
            rk = lambda x: pd.Series(x).rank().values
            y, xpv, z = rk(s[meas + "_" + v]), rk(s.pv_umis), rk(s.host_umis)
            res = lambda u: u - np.polyval(np.polyfit(z, u, 1), z)
            part = np.corrcoef(res(y), res(xpv))[0, 1]
            assert abs(spearmanr(s[meas + "_" + v], s.pv_umis).correlation - a) < 1e-6 and abs(part - b) < 1e-4, (v, c, meas, part, b)
print("checks: score and genes detected from the UMIs equal the earlier run's for every cell; rho and partial rho (host UMIs held constant), score and fraction vs PV, recomputed equal the CSV, both versions")

BINS = [0, 1e-12, 1, 2, 4, 8, np.inf]
BLAB = ["0", ">0 to <1", "1 to <2", "2 to <4", "4 to <8", "≥8"]
HCOL = ["#ffffff", "#d7ecef", "#a6d3da", "#67aebd", "#2e7891", "#123a4f"]
CMAP = ListedColormap(HCOL)

def heat_matrix(genes, v):
    """genes x cells, bin index; cells in collection order, replicate order, then panel genes detected (most first)."""
    cols, edges = [], []                                    # edges: (collection, replicate, n)
    for c in ORDER:
        for rep in sorted(P[P.collection == c].replicate.unique(), key=str.upper):
            s = P[(P.collection == c) & (P.replicate == rep)].sort_values("genes_detected_" + v, ascending=False, kind="mergesort")
            cols.append(s); edges.append((c, rep, len(s)))
    S = pd.concat(cols)
    r = S[genes].values.T / S.host_umis.values * 1e4
    return np.digitize(r, BINS[1:-1], right=False), edges   # 0 | >0-<1 | 1-<2 | 2-<4 | 4-<8 | >=8

def bins_check(B, genes):
    assert B.min() >= 0 and B.max() <= 5

def fig_x(v, layout):
    genes, shown = panel(v); n = len(genes)
    # two blocks, split at the function-group boundary nearest the middle
    cuts = [i for i in range(1, n) if GRP[shown[genes[i]]] != GRP[shown[genes[i - 1]]]]
    cut = min(cuts, key=lambda i: abs(i - n / 2)); half = max(cut, n - cut)
    B, edges = heat_matrix(genes, v); bins_check(B, genes)
    ncell = B.shape[1]; assert ncell == len(P)
    H = 8.75
    fig, ax_in = page(H)
    banner(fig, H, "Figure 6 · Expression of %d induced host genes in individual HAP1 cells" % n)
    RH, TOP = 0.122, 0.92                                   # row height (in); top of the heat maps from the page top
    WH = 2.74; XL = (0.66, 0.66 + WH + 0.72)                # heat map width; left edges of the two blocks
    hA = half * RH
    letter(fig, H, "A", 0.08, H - 0.36)
    for b, (g0, g1) in enumerate(((0, cut), (cut, n))):
        ax = ax_in(XL[b], H - TOP - hA, WH, hA)
        sub = B[g0:g1]
        if sub.shape[0] < half: sub = np.vstack([sub, np.full((half - sub.shape[0], ncell), -1)])
        # one column per cell (collaborator 12-02): interpolation "none" keeps the native genes x cells array in the PDF.
        # (Before: "antialiased" resampled it to 1,644 px wide, averaging ~11 cells per pixel and blending bins into tints
        # that are not on the key.)
        im = ax.imshow(np.ma.masked_less(sub, 0), aspect="auto", cmap=CMAP, vmin=-0.5, vmax=5.5, interpolation="none",
                       extent=(0, ncell, half, 0))
        assert im.get_array().shape == (half, ncell)
        ax.set_yticks(np.arange(g1 - g0) + 0.5); ax.set_yticklabels([it(shown[g]) for g in genes[g0:g1]])
        ax.tick_params(axis="y", length=0, pad=2); ax.set_xticks([])
        for sp in ax.spines.values(): sp.set_visible(False)
        x, top = 0, -0.02
        for i, (c, rep, k) in enumerate(edges):              # collection and replicate heads; white rules between collections
            if i and edges[i - 1][0] != c: ax.axvline(x, color="white", lw=1.2)
            ax.text(x + k / 2, -0.25, rep.upper(), ha="center", va="bottom", fontsize=8, color="#444444")
            x += k
        x = 0
        for c in ORDER:
            k = sum(e[2] for e in edges if e[0] == c)
            ax.text(x + k / 2, -1.55, LAB[c].replace(" mock", "\nmock"), ha="center", va="bottom", fontsize=8, fontweight="bold",
                    linespacing=0.95)
            x += k
        ax.set_xlim(0, ncell); ax.set_ylim(half, 0)
    # colour key for A
    yk = H - TOP - hA - 0.3
    fig.text(0.66 / 7.0, yk / H, "UMIs per 10,000 host UMIs", fontsize=8, fontweight="bold", va="center")
    for i, (lab, col) in enumerate(zip(BLAB, HCOL)):
        x = 2.25 + i * 0.78
        fig.patches.append(Rectangle(((x) / 7.0, (yk - 0.06) / H), 0.2 / 7.0, 0.12 / H, transform=fig.transFigure, fc=col,
                                     ec="#888888", lw=0.4))
        fig.text((x + 0.25) / 7.0, yk / H, lab, fontsize=8, va="center")
    # B, C. C ii: fraction detected on the down-sampled values ( `_ds`: 840 host UMIs)
    yB = yk - 0.85 - 1.3                                     # bottom of row 2's axes (3-line C titles)
    sc = P["score_" + v].values; col = pd.Categorical(P.collection, ORDER, ordered=True).codes
    lim0 = 0.06; frac0 = 100 * np.mean(sc <= lim0)
    specs = [(None, (0, lim0)), (None, (0, np.ceil(sc.max() * 105) / 100))]     # author 12-04: no titles; the zoom is drawn
    print("B: zoomed range holds %.1f%% of cells" % frac0)
    ws, xs = 1.25, [0.62, 2.12]                               # gap 0.25 in (was 0.48): the right plot's ticks are on its right
    B_TOP, B_DROP = 1.38, 0.315                               # B's plots: top at C i's top (CT); bottom 0.315 in below yB
    ZF, ZE = "#ededed", "#9a9a9a"                             # zoom ground and lines
    axZ = []
    rng = np.random.default_rng(20261201)
    jit = rng.uniform(-0.32, 0.32, len(sc))
    for j, (ttl, yl) in enumerate(specs):
        ax = ax_in(xs[j], yB - B_DROP, ws, B_TOP + B_DROP)      # author 12-05: as tall as C (was yB, 1.3)
        if j == 0: letter(fig, H, "B", 0.08, yB + 1.3 + 0.62)
        for k, c in enumerate(ORDER):
            mk = col == k
            ax.scatter(k + jit[mk], sc[mk], s=0.8, color=CC[c], edgecolors="black" if c == "Mock" else "none",
                       linewidths=0.08 if c == "Mock" else 0, alpha=0.5, rasterized=True)
            med = np.median(sc[mk]); ax.plot([k - 0.38, k + 0.38], [med, med], color="black", lw=1.3, zorder=4)
        ax.set_xlim(-0.6, len(ORDER) - 0.4); ax.set_ylim(*yl)
        ax.set_xticks(range(len(ORDER))); ax.set_xticklabels([LAB[c] for c in ORDER], rotation=40, ha="right", rotation_mode="anchor")
        ax.set_ylabel("expression score" if j == 0 else "", labelpad=2)
        if j == 1:
            ax.yaxis.tick_right(); ax.spines["left"].set_visible(False); ax.spines["right"].set_visible(True)
        axZ.append(ax)
    # the zoom: grey band on the full-range plot = the left plot's grey ground; lines from its corners to the band's
    a0, a1 = axZ; x0_, x1_ = a1.get_xlim()
    a1.add_patch(Rectangle((x0_, 0), x1_ - x0_, lim0, fc=ZF, ec=ZE, lw=0.6, zorder=0))
    a0.add_patch(Rectangle((0, 0), 1, 1, transform=a0.transAxes, fc=ZF, ec=ZE, lw=0.6, zorder=0, clip_on=False))
    for ya, yb in ((1, lim0), (0, 0)):
        fig.add_artist(ConnectionPatch((1, ya), (x0_, yb), coordsA=a0.transAxes, coordsB=a1.transData, color=ZE, lw=0.6))
    # C (collaborator 12-02: "rectangular on the x-axis"): C i over C ii at the right of B, each wider than tall, one PV axis
    # (labelled under C ii); rho and partial rho inside each panel where they cover fewest cells.
    s6 = P[P.collection == "6 h"]; o = np.argsort(s6.host_umis.values)[::-1]          # deepest first
    XC, WC, HC, GAP, CT = 4.32, 2.43, 0.92, 0.12, 1.38      # CT: top of C i above yB (B's old bottom)
    assert CT == B_TOP
    letter(fig, H, "C", XC - 0.6, yB + 1.3 + 0.62)
    rr = fig.canvas.get_renderer(); spots = []
    xx = np.log10(1 + s6.pv_umis.values)
    for j, (yy, yl, name, ylab, meas) in enumerate((
            (s6["score_" + v].values, None, "i  score, 6 h", "expression\nscore", "score"),
            (s6["fraction_" + v].values + JIT(len(s6), n), (0, 1), "ii  fraction, 6 h", "fraction\ndetected", "fraction"))):
        y0 = yB + CT - HC - j * (HC + GAP)
        ax = ax_in(XC, y0, WC, HC)
        ax.scatter(xx[o], yy[o], s=0.8, c=s6.host_umis.values[o], cmap=UMICMAP, norm=UMINORM, alpha=0.7, linewidths=0, rasterized=True)
        z6 = bool((s6.pv_umis == 0).any()); pv_axis(ax, label=False, zero=z6); ax.set_ylim(*(yl or (0, None)))
        if j == 1:
            ax.set_yticks([0, 0.25, 0.5, 0.75, 1]); ax.set_yticklabels(["0", ".25", ".5", ".75", "1"]); ax.set_xlabel("PV RNA (UMIs)", labelpad=2)
        else:
            ax.tick_params(labelbottom=False)
        ax.set_ylabel(ylab, labelpad=2, linespacing=1.0)
        (xl0, xl1), (yl0, yl1) = ax.get_xlim(), ax.get_ylim()
        xf, yf = (xx - xl0) / (xl1 - xl0), (yy - yl0) / (yl1 - yl0)
        best = None                                      # two-line or three-line label, wherever it covers fewest cells
        for txt in (rho_txt(v, "6 h", meas, sep="; "), rho_txt(v, "6 h", meas)):   # author 12-03: no panel-name line
            for ya in (0.97, 0.8):
                for xa, ha in ((0.03, "left"), (0.97, "right")):
                    t = ax.text(xa, ya, txt, transform=ax.transAxes, ha=ha, va="top", fontsize=8, linespacing=1.05)
                    bb = t.get_window_extent(rr).transformed(ax.transAxes.inverted()); t.remove()
                    k = int(((xf >= bb.x0 - 0.01) & (xf <= bb.x1 + 0.01) & (yf >= bb.y0 - 0.02) & (yf <= bb.y1 + 0.02)).sum())
                    if best is None or k < best[0]: best = (k, xa, ha, ya, txt)
        k, xa, ha, ya, txt = best
        ax.text(xa, ya, txt, transform=ax.transAxes, ha=ha, va="top", fontsize=8, linespacing=1.05, zorder=0.5)
        spots.append((meas, k))
    print("C labels: cells under each (score, fraction):", spots)
    assert all(k <= 3 for _, k in spots), spots             # any covered cell is drawn over the text, never hidden
    umi_bar(fig, H, 5.2, yB + CT + 0.22, 1.55)
    fig.canvas.draw()                                         # author 12-05: B's and C ii's tick labels end level
    lowB = min(t.get_window_extent(rr).y0 for t in axZ[0].get_xticklabels()) / fig.dpi
    lowC = min(t.get_window_extent(rr).y0 for t in ax.get_xticklabels() if t.get_text()) / fig.dpi
    print("B tick labels end %.3f in, C ii's %.3f in" % (lowB, lowC)); assert abs(lowB - lowC) < 0.03
    return fig, H

def JIT(k, n, seed=[20261202]):
    """Display-only vertical jitter for fraction detected: uniform within +-1/(2n), half of one k/n step, so the
    stripes at whole numbers of genes do not read as low resolution. Seeded; every call draws fresh values."""
    seed[0] += 1
    return np.random.default_rng(seed[0]).uniform(-0.5 / n, 0.5 / n, k)

SX_ORDER = [c for c in ORDER if c != "6 h mock"]       #: its PV RNA is ambient, so it leaves Fig SX
PVTOP = 10 ** int(np.ceil(np.log10(P[P.collection.isin(SX_ORDER)].pv_umis.max())))   # next decade above the largest value
SXZERO = bool((P[P.collection.isin(SX_ORDER)].pv_umis == 0).any())
def pv_axis(ax, label=True, zero=True, rotate=False):
    """: every decade labelled up to PVTOP; a 0 tick only when the panel plots cells with zero PV RNA."""
    T = ([0] if zero else []) + [10 ** k for k in range(0 if zero else 1, int(np.log10(PVTOP)) + 1)]
    ax.set_xticks(np.log10(1 + np.array(T))); ax.set_xticklabels([format(t, ",") for t in T],
                                                                rotation=45 if rotate else 0, ha="right" if rotate else "center",
                                                                rotation_mode="anchor" if rotate else "default")
    ax.set_xlim(-0.08 if zero else np.log10(1 + 3), np.log10(1 + PVTOP) + 0.06)
    if label: ax.set_xlabel("PV RNA (UMIs per cell)", labelpad=2)

def fig_sx(v):
    """: two columns x five rows. Column A = expression score, column B = fraction of the panel detected
    (display jitter,, drawn in the same order as before so the jitter is unchanged); one row per collection, named once
    at the left; rho and partial rho inside each panel, at the first spot along the top with no points under it (checked; 2 of the 3,408 6 h cells fall on that panel's label and are drawn over it); PV RNA axis labelled
    on the bottom row only; one colour bar. Every cell at full depth, coloured by host UMIs (log scale); rho and partial
    rho (host UMIs held constant) from 's rg73 table. Same scales and 0 tick as the / page."""
    genes, _ = panel(v); n = len(genes)
    H = 8.8
    fig, ax_in = page(H)
    banner(fig, H, "Figure S4 · Host gene expression and captured PV RNA across collections")
    yt = np.array([0, 0.001, 0.003, 0.01, 0.03, 0.1, 0.3])
    XA, XB, W_ = 1.32, 4.38, 2.42                            # column left edges and panel width (inches)
    TOP, PH, PITCH = H - 1.0, 1.22, 1.5                      # top of row 1, panel height, row pitch
    for L, x0, head in (("A", XA, "%d-gene expression score" % n), ("B", XB, "fraction of the %d genes detected" % n)):
        letter(fig, H, L, x0 - 0.5, TOP + 0.33)
        fig.text(x0 / 7.0, (TOP + 0.1) / H, head, fontsize=9, fontweight="bold", va="bottom")
    umi_bar(fig, H, 4.7, H - 0.47, 2.1)                      # once, top right under the banner
    rr = fig.canvas.get_renderer(); corners = []
    last = len(SX_ORDER) - 1
    for r, c in enumerate(SX_ORDER):
        s = P[P.collection == c]; o = np.argsort(s.host_umis.values)[::-1]
        y0 = TOP - PH - r * PITCH
        fig.text(0.1 / 7.0, (y0 + PH / 2 + 0.09) / H, LAB[c], fontsize=9, fontweight="bold", va="center")
        fig.text(0.1 / 7.0, (y0 + PH / 2 - 0.09) / H, "%s cells" % format(len(s), ","), fontsize=8, va="center")
        for x0, meas in ((XA, "score"), (XB, "fraction")):
            ax = ax_in(x0, y0, W_, PH)
            if meas == "score":
                yy = np.log10(1 + 1000 * s["score_" + v].values)
                ax.set_yticks(np.log10(1 + 1000 * yt)); ax.set_yticklabels(["0", ".001", ".003", ".01", ".03", ".1", ".3"])
                ax.set_ylim(0, np.log10(1 + 1000 * 0.35))
            else:
                yy = s["fraction_" + v].values + JIT(len(s), n)
                ax.set_ylim(0, 1); ax.set_yticks([0, 0.25, 0.5, 0.75, 1]); ax.set_yticklabels(["0", ".25", ".5", ".75", "1"])
            xx = np.log10(1 + s.pv_umis.values)
            ax.scatter(xx[o], yy[o], s=0.8, c=s.host_umis.values[o], cmap=UMICMAP, norm=UMINORM, alpha=0.7, linewidths=0,
                       rasterized=True)
            pv_axis(ax, label=(r == last), zero=SXZERO)       # one axis for every panel; labelled on the bottom row only
            if r != last: ax.tick_params(labelbottom=False)
            # rho text: the top corner with no points under it
            (xl0, xl1), (yl0, yl1) = ax.get_xlim(), ax.get_ylim()
            xf, yf = (xx - xl0) / (xl1 - xl0), (yy - yl0) / (yl1 - yl0)
            best = None                                      # first free spot: top edge first, then lower on the left
            for ya in (0.97, 0.8, 0.63):
                for side, xa, ha in (("left", 0.03, "left"), ("right", 0.97, "right"), ("centre", 0.5, "center")):
                    t = ax.text(xa, ya, rho_txt(v, c, meas), transform=ax.transAxes, ha=ha, va="top", fontsize=8, linespacing=1.05)
                    bb = t.get_window_extent(rr).transformed(ax.transAxes.inverted())
                    k = int(((xf >= bb.x0 - 0.01) & (xf <= bb.x1 + 0.01) & (yf >= bb.y0 - 0.02) & (yf <= bb.y1 + 0.02)).sum())
                    t.remove()
                    if best is None or k < best[0]: best = (k, "%s %.2f" % (side, ya), xa, ha, ya)
                if best[0] == 0: break
            k, side, xa, ha, ya = best
            ax.text(xa, ya, rho_txt(v, c, meas), transform=ax.transAxes, ha=ha, va="top", fontsize=8, linespacing=1.05,
                    zorder=0.5)                                # under the points: a stray cell is drawn, never hidden
            corners.append((c, meas, side, k))
    print("rho text corners (collection, measure, corner, points under it):", corners)
    assert all(k <= 2 for *_, k in corners), "a rho label sits over plotted cells"   # 6 h score: 2 of 3,408 cells, drawn over it
    return fig, H

if __name__ == "__main__":
    v = "v2"                                                  #: v2 is the version; plain names
    fig, H = fig_x(v, "A-C"); save(fig, os.path.join(HERE, "Figure 6")); plt.close(fig)   #: X -> 6, SX -> S4
    fig, H = fig_sx(v); save(fig, os.path.join(HERE, "Figure S4")); plt.close(fig)
