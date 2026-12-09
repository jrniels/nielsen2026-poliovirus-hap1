#!/usr/bin/env python3
"""Figure 4 at 8 pt (author 11-20 15:35). 2026-11-20. Rebuilt from the curated workbook (the same values as
the placed page). A: tree, fixed-effect coefficients and log10 BH-adjusted p for the 142 genes; 54 genes named (exposure
BH < 0.01; author 11-20 16:08, option 3) in row-order groups, one bracket each, since 142 names cannot be 8 pt. B: coefficient against p.
C: log2 FC vs mock for FOS, EGR1, IER2. D: cluster means (SD) and cluster profiles (mean, 25th-75th percentile).
One effect order throughout (PV-stock exposure, viral RNA/cell, time); the placed A put time first.
VALUES current/Figure 04/data curated for craig/Figure 4 data.xlsx.
CHECKS complete linkage on the three coefficients reproduces the sheet's row order and 4 clusters; BH recomputes from the
        raw p; log2 FC = log2((AUC + 1)/(mock + 1)); D's means, SDs and percentiles recompute from the per-gene values.
OUT Figure 4.{pdf,svg,png}.
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "supp 8pt 20261120"))
import numpy as np, pandas as pd
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm, Normalize
from matplotlib.lines import Line2D
from scipy.cluster.hierarchy import linkage
from supp8 import ms, page, banner, letter, save, it, plt
HERE = os.path.dirname(os.path.abspath(__file__))
WB = pd.ExcelFile(ms("current", "Figure 04", "data curated for craig", "Figure 4 data.xlsx"))
A = WB.parse("A, B plotted").set_index("gene")
RAW = WB.parse("raw - model outputs").set_index("gene").reindex(A.index)
CD = WB.parse("C, D plotted")
EFF = ["PV-stock exposure", "viral RNA/cell", "time"]
COND = ["Mock", "30 min", "60 min", "90 min", "60 + 30 min", "60 + 60 min"]
XC = [0, 1, 2, 3, 4.3, 5.3]; XLAB = ["Mock", "30", "60", "90", "60 + 30", "60 + 60"]
# ---- checks
assert len(A) == 142
X = A[[e + ": coefficient" for e in EFF]].values
Z = linkage(X, "complete")
from scipy.cluster.hierarchy import dendrogram, fcluster
leaves = [A.index[i] for i in dendrogram(Z, no_plot=True)["leaves"]]
assert leaves == A.sort_values("row order").index.tolist()
assert (pd.crosstab(fcluster(Z, 4, "maxclust"), A.cluster).values == np.diag([11, 5, 19, 107])).all()
for e in EFF:
    p = RAW[e + ": p, raw (model output)"].values; n = len(p); o = np.argsort(p)
    q = np.empty(n); q[o] = np.minimum(1, np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1])
    assert np.allclose(q, A[e + ": BH-adjusted p"]) and np.allclose(np.log10(q), A[e + ": log10(BH-adjusted p)"])
    assert np.allclose(RAW[e + ": coefficient (model output)"], A[e + ": coefficient"])
G = CD.dropna(subset=["gene"]).set_index("gene")
for c in COND[1:]:
    assert np.allclose(G["log2 FC vs mock, " + c], np.log2((G["AUC per 1,000 cells, " + c] + 1) / (G["AUC per 1,000 cells, Mock"] + 1)))
DT = CD.dropna(subset=["D: cluster"]).set_index("D: cluster")
for k in (1, 2, 3, 4):
    gk = A[A.cluster == k]; assert DT.loc[k, "genes"] == len(gk)
    for e in EFF:
        assert np.isclose(DT.loc[k, "mean coefficient, " + e], gk[e + ": coefficient"].mean())
        assert np.isclose(DT.loc[k, "SD coefficient, " + e], gk[e + ": coefficient"].std(ddof=1))
    fk = G.loc[gk.index]
    for c in COND:
        assert np.isclose(DT.loc[k, "mean log2 FC, " + c], fk["log2 FC vs mock, " + c].mean())
        lo, hi = np.percentile(fk["log2 FC vs mock, " + c], [25, 75])
        assert np.isclose(DT.loc[k, "25th percentile, " + c], lo) and np.isclose(DT.loc[k, "75th percentile, " + c], hi)
# r3: name the genes the paper names elsewhere: every main figure, the main text (DUSP6) and S3's table
ELSEWHERE = {"CCN2", "CDKN1A", "CSRNP1", "DNAJB1", "DNAJB9", "DUSP6", "EGR1", "EGR2", "EGR3", "F3", "FA2H", "FOS", "FOSB",
             "FOSL2", "GADD45A", "GADD45B", "GDF15", "GEM", "HMOX1", "HSPA1A", "HSPA1B", "IER2", "IER3", "IRF1", "IRF9", "JUN",
             "KLF10", "KLF6", "MCL1", "NR4A1", "PIM1", "PPP1R15A", "PTGS2", "RHOB", "SGK1", "SGMS2", "TRIB1", "TXNIP", "ZFP36",
             "ARRDC3", "SERPINE1"}
NAMED = A[A.index.isin(ELSEWHERE)].sort_values("row order").index.tolist()
assert len(NAMED) == 41 == len(ELSEWHERE)
print("checks: tree and clusters reproduce; BH recomputes; log2 FC = log2((AUC+1)/(mock+1)); D recomputes; 41 named")

H = 9.0                                    # ASM box
fig, ax_in = page(H)
banner(fig, H, "Figure 4 · Mixed-effects analysis of factors associated with expression of individual genes")
CMAP_C = LinearSegmentedColormap.from_list("coef", ["#1b8fc4", "#ffffff", "#d23369"]); NORM_C = TwoSlopeNorm(0, -2, 2)
CMAP_P = LinearSegmentedColormap.from_list("p", ["#ffffff", "#7a0b16"]).reversed(); NORM_P = Normalize(-5, 0)
CMAP_P.set_under("#7a0b16")

# ---- A
letter(fig, H, "A", 0.06, H - 0.42)
RO = A["row order"]; NPOS = RO.max() + 1
HT, HB = H - 0.97, 1.2                                 # heatmap top and bottom (in)
yrow = lambda r: HT - (r + 0.5) * (HT - HB) / NPOS      # row centre, inches from the page bottom
XCH, XPH, CW = 1.0, 1.74, 0.20                          # coefficient heatmap left, p heatmap left, column width
def heat(x0, vals, cmap, norm):
    ax = ax_in(x0, HB, 3 * CW, HT - HB); ax.axis("off")
    M = np.full((NPOS, 3), np.nan)
    for g, r in A.iterrows(): M[int(r["row order"])] = vals.loc[g].values
    ax.pcolormesh(np.arange(4), np.arange(NPOS + 1), M, cmap=cmap, norm=norm, edgecolors="face", linewidth=0.15)   # face edges: no seams
    ax.set_xlim(0, 3); ax.set_ylim(NPOS, 0)
    return ax
heat(XCH, A[[e + ": coefficient" for e in EFF]], CMAP_C, NORM_C)
axP = heat(XPH, A[[e + ": log10(BH-adjusted p)" for e in EFF]], CMAP_P, NORM_P)
for j, e in enumerate(EFF):
    s = A[A[e + ": BH-adjusted p"] < 0.05]
    axP.scatter(np.full(len(s), j + 0.5), s["row order"] + 0.5, s=3.2, facecolors="white", edgecolors="black", linewidths=0.3,
                zorder=3)                                   # white with a thin black rim, as its key
for x0 in (XCH, XPH):
    for j, e in enumerate(EFF):
        fig.text((x0 + (j + 0.5) * CW) / 7.0, (HB - 0.05) / H, e, rotation=90, ha="center", va="top", fontsize=8)
# headers and colour scales above the heatmaps
fig.text(XCH / 7.0, (H - 0.45) / H, "fixed effect", fontsize=8.5, va="top")
fig.text(XPH / 7.0, (H - 0.45) / H, "log10(p-value), BH-adjusted", fontsize=8.5, va="top")
for x0, cmap, norm, ticks, ext in ((XCH, CMAP_C, NORM_C, [-2, 0, 2], "neither"), (XPH, CMAP_P, NORM_P, [-4, -2, 0], "min")):
    cax = ax_in(x0, H - 0.87, 3 * CW, 0.06)
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal", extend=ext,
                      extendfrac=0.08)
    cb.set_ticks(ticks); cb.set_ticklabels([("%d" % t).replace("-", "−") for t in ticks])
    cax.xaxis.set_ticks_position("top"); cax.tick_params(length=2, pad=1.5); cb.outline.set_linewidth(0.5)
# tree: complete linkage, leaves at their rows, root at the left
TX0, TX1 = 0.36, 0.96
hmax = Z[:, 2].max(); tx = lambda h: TX1 - (TX1 - TX0) * h / hmax
axT = ax_in(0, 0, 7.0, H); axT.axis("off"); axT.set_xlim(0, 7.0); axT.set_ylim(0, H)
pos = {i: yrow(A["row order"].iloc[i]) for i in range(len(A))}; hgt = {i: 0.0 for i in range(len(A))}
for k, (a, b, h, _) in enumerate(Z):
    a, b = int(a), int(b); n = len(A) + k
    for c in (a, b): axT.plot([tx(hgt[c]), tx(h)], [pos[c], pos[c]], color="black", lw=0.45, solid_capstyle="butt")
    axT.plot([tx(h), tx(h)], [pos[a], pos[b]], color="black", lw=0.45, solid_capstyle="butt")
    pos[n] = (pos[a] + pos[b]) / 2; hgt[n] = h
cut = (Z[-4, 2] + Z[-3, 2]) / 2
axT.plot([tx(cut)] * 2, [HB, HT], color="0.45", lw=0.6, ls=(0, (2, 2)))
for k in (1, 2, 3, 4):
    r = A[A.cluster == k]["row order"]; y0, y1 = yrow(r.min()) + 0.02, yrow(r.max()) - 0.02
    axT.plot([0.27, 0.27], [y0, y1], color="black", lw=0.6)
    axT.text(0.2, (y0 + y1) / 2, str(k), ha="right", va="center", fontsize=8)
fig.text(0.06 / 7.0, (HT + 0.08) / H, "cluster", fontsize=8, va="bottom")
# names (r3, author 11-20: no comma lists): one per line, each with its own leader, placed as close to its row as an 8-pt
# line pitch allows (isotonic fit; order kept, so leaders never cross)
LX0 = XPH + 3 * CW + 0.02
n = len(NAMED); PITCH = 0.125
ty = np.array([yrow(A.loc[g, "row order"]) for g in NAMED])
z = -ty - np.arange(n) * PITCH; out = []
for v in z:
    out.append([v, 1])
    while len(out) > 1 and out[-2][0] / out[-2][1] > out[-1][0] / out[-1][1]:
        a_, b_ = out.pop(); out[-1][0] += a_; out[-1][1] += b_
zz = np.concatenate([[s_ / c_] * c_ for s_, c_ in out])
zz = np.clip(zz, -(HT - PITCH / 2), -(HB + PITCH / 2) - (n - 1) * PITCH)
ly = -(zz + np.arange(n) * PITCH)
assert np.all(np.diff(-ly) >= PITCH - 1e-9)
for g, y, yl in zip(NAMED, ty, ly):
    axT.plot([LX0, LX0 + 0.06, LX0 + 0.26, LX0 + 0.31], [y, y, yl, yl], color="0.35", lw=0.4)
    axT.text(LX0 + 0.34, yl, it(g), ha="left", va="center", fontsize=8)
print("names: %d, one per line" % n)
axT.scatter([XPH + 3 * CW + 0.16], [H - 0.84], s=9, facecolors="white", edgecolors="black", linewidths=0.5)   # with the other keys
axT.text(XPH + 3 * CW + 0.24, H - 0.84, "BH-adjusted p < 0.05", va="center", fontsize=8)

# ---- B
RX = 4.05
letter(fig, H, "B", 3.6, H - 0.42)
axB = ax_in(RX, H - 2.2, 2.85, 1.5)
MK = {"PV-stock exposure": ("o", "#2b5fd9"), "viral RNA/cell": ("s", "#d62728"), "time": ("^", "#2ca02c")}
for e in EFF:
    m, c = MK[e]
    axB.scatter(A[e + ": log10(BH-adjusted p)"], A[e + ": coefficient"], marker=m, s=10, facecolors="none", edgecolors=c,
                linewidths=0.6, label=e, zorder=2 if e != "time" else 1)
axB.axvline(np.log10(0.05), color="0.3", lw=0.6, ls=(0, (3, 2))); axB.axhline(0, color="0.3", lw=0.6, ls=(0, (1, 1.5)))
axB.set_xlim(0.4, -10.4); axB.set_xticks([0, -2, -4, -6, -8, -10])
axB.set_xticklabels(["0", "−2", "−4", "−6", "−8", "−10"])
axB.set_yticks([-1, 0, 1, 2]); axB.set_yticklabels(["−1", "0", "1", "2"])
axB.set_xlabel("log10(p-value), BH-adjusted"); axB.set_ylabel("fixed effect")
axB.legend(loc="lower left", bbox_to_anchor=(-0.02, 1.02), ncol=3, frameon=False, borderaxespad=0, handletextpad=0.2,
           columnspacing=0.9)

# ---- C
letter(fig, H, "C", 3.6, H - 2.75)
for k, g in enumerate(["FOS", "EGR1", "IER2"]):
    ax = ax_in(RX + k * 1.0, H - 3.9, 0.85, 0.85)
    v = G.loc[g, ["log2 FC vs mock, " + c for c in COND]].values.astype(float)
    ax.plot(XC[:4], v[:4], color="black", lw=0.9, marker="o", ms=2.5); ax.plot(XC[4:], v[4:], color="black", lw=0.9, marker="o", ms=2.5)
    ax.axvline(3.65, color="0.4", lw=0.6, ls=(0, (3, 2))); ax.axhline(0, color="0.3", lw=0.6, ls=(0, (1, 1.5)))
    ax.set_ylim(-0.2, 3); ax.set_yticks([0, 1, 2, 3]); ax.set_xlim(-0.4, 5.7)
    if k: ax.set_yticklabels([])
    else: ax.set_ylabel("log2 FC vs mock")
    ax.set_xticks(XC); ax.set_xticklabels(XLAB, rotation=90); ax.set_title(it(g), fontsize=9, pad=3)

# ---- D
letter(fig, H, "D", 3.6, H - 4.5)
TX, TW, TH = 4.3, 0.85, 0.3; TY = H - 4.95
for j, e in enumerate(EFF):
    fig.text((TX + (j + 0.5) * TW) / 7.0, (TY + 0.03) / H, {"PV-stock exposure": "PV-stock\nexposure",
             "viral RNA/cell": "viral\nRNA/cell", "time": "time"}[e], ha="center", va="bottom", fontsize=8, linespacing=1.0)
axD = ax_in(TX, TY - 4 * TH, 3 * TW, 4 * TH); axD.set_xlim(0, 3); axD.set_ylim(4, 0); axD.axis("off")
for i, k in enumerate((1, 2, 3, 4)):
    fig.text((TX - 0.08) / 7.0, (TY - (i + 0.5) * TH) / H, str(k), ha="right", va="center", fontsize=8)
    for j, e in enumerate(EFF):
        m, s = DT.loc[k, "mean coefficient, " + e], DT.loc[k, "SD coefficient, " + e]
        axD.add_patch(plt.Rectangle((j, i), 1, 1, facecolor=CMAP_C(NORM_C(m)), edgecolor="white", lw=1.0))
        axD.text(j + 0.5, i + 0.5, ("%+.2f (%.2f)" % (m, s)).replace("-", "−"), ha="center", va="center",
                 fontsize=8, linespacing=1.0)
fig.text((TX - 0.3) / 7.0, (TY - 2 * TH) / H, "cluster", rotation=90, ha="center", va="center", fontsize=8.5)
fig.text((TX + 1.5 * TW) / 7.0, (TY - 4 * TH - 0.05) / H, "fixed effect, mean (SD)", ha="center", va="top", fontsize=8.5)
PY = [H - 7.25, H - 8.15]
letter(fig, H, "E", 3.6, H - 6.38)                 # cluster profiles: their own panel
for i, k in enumerate((1, 2, 3, 4)):
    r, c = divmod(i, 2)
    ax = ax_in(RX + c * 1.48, PY[r], 1.35, 0.6)
    mu = DT.loc[k, ["mean log2 FC, " + x for x in COND]].values.astype(float)
    lo = DT.loc[k, ["25th percentile, " + x for x in COND]].values.astype(float)
    hi = DT.loc[k, ["75th percentile, " + x for x in COND]].values.astype(float)
    for sl in (slice(0, 4), slice(4, 6)):
        ax.fill_between(XC[sl], lo[sl], hi[sl], color="0.82", lw=0)
        ax.plot(XC[sl], mu[sl], color="black", lw=0.9, marker="o", ms=2.5)
    ax.axvline(3.65, color="0.4", lw=0.6, ls=(0, (3, 2))); ax.axhline(0, color="0.3", lw=0.6, ls=(0, (1, 1.5)))
    ax.set_ylim(-1, 2); ax.set_yticks([-1, 0, 1, 2]); ax.set_xlim(-0.4, 5.7); ax.set_xticks(XC)
    ax.set_yticklabels(["−1", "0", "1", "2"] if c == 0 else [])
    ax.set_xticklabels(XLAB if r == 1 else [], rotation=90)
    ax.set_title("cluster %d (%d genes)" % (k, DT.loc[k, "genes"]), fontsize=8.5, pad=2)
    if c == 0 and r == 1: ax.set_ylabel("log2 FC vs mock", y=1.21)

stem = os.path.join(HERE, "Figure 4")
save(fig, stem)
print("wrote Figure 4.{pdf,svg,png}")
