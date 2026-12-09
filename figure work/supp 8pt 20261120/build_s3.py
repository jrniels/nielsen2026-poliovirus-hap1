#!/usr/bin/env python3
"""Figure S3 at 8 pt with its banner (S3 keeps its number, and gains the banner it lacked as a composite).
 2026-11-20. Same panels, words and values as the placed S3
(compose_s3_20261031.py over supp_auc_direction_s3.py --version plus --r2 and s3E_named_genes_r4_20261026.py), drawn as
one page. Changes made for 8 pt: log axes read in decimals (1, 10, 100...) instead of 10^n with 6 pt superscripts; "log2"
without a subscript; in E, p values below 0.001 keep the m×10^e form with the exponent set at 8 pt, raised; E's note at 8 pt.
  A genes passing the two-fold filter, induced and reduced, on summed AUC (scales with cell number) and per 1,000 cells
  B |log2 fold change| between the two replicates of each condition, every eligible gene: the filter's threshold vs the noise
  C the 184 selected genes: mock expression against their largest log2 fold change
  D every induced and reduced gene's trajectory, median in bold; median Spearman mock to 90 min
  E named genes: peak fold change, cluster, BH-adjusted p for the three fixed effects
VALUES current/Figure S3/data curated for craig/Figure S3 data.xlsx ('A plotted', 'B plotted', 'C, D plotted', 'E plotted');
CHECKS A's counts equal the C, D sheet's sets; B's 64,128 comparisons and the 1 reaching the threshold; D's drawn medians and
        median rho equal the sheet's; E equals figure work/AUC filter direction/data/s3E_named_genes_values_20261026.csv
        (p values exactly; peaks within that file's rounding: HSPA1A printed 1.61 on the placed page, 1.615080 -> 1.62 here).
OUT Figure S3.{pdf,svg,png} beside this script.
"""
import os
import numpy as np, pandas as pd
from matplotlib.lines import Line2D
from supp8 import ms, page, banner, letter, save, HERE, plt

WB = pd.ExcelFile(ms("current", "Figure S3", "data curated for craig", "Figure S3 data.xlsx"))
UP, DN, BOTH = "#1f9fd8", "#e8457a", "#7a7a7a"
DARK = {UP: "#0e5f86", DN: "#a3174c"}
ORDER = ["Mock", "30 min", "60 min", "90 min", "60 + 30 min", "60 + 60 min"]

A = WB.parse("A plotted").set_index(WB.parse("A plotted").columns[0])
B = WB.parse("B plotted")
CD = WB.parse("C, D plotted")
E = WB.parse("E plotted")
# ---- checks
nset = CD.set.value_counts()
assert (nset["induced"], nset["reduced"], nset["both directions"]) == tuple(A.iloc[1, :3]) == (141, 42, 1)
v = B.iloc[:, 13:19].values.ravel(); v = v[~np.isnan(v)]
assert len(v) == int(B["comparisons"].iloc[0]) == 64128 and int((np.abs(v) >= 1).sum()) == int(B["reaching |log2 FC| >= 1"].iloc[0]) == 1
DC = ["D: log2 FC, " + c for c in ORDER]
med = CD.iloc[:, 16:24].dropna(subset=[CD.columns[16]]).set_index(CD.columns[16])
for s in ("induced", "reduced"):
    m = CD[CD.set == s][DC].median().values
    assert np.abs(m - med.loc[s, ORDER].values.astype(float)).max() < 1e-6, s
    assert abs(CD[CD.set == s].iloc[:, 14].median() - med.loc[s].iloc[-1]) < 1e-9, s
RHO = {s: CD[CD.set == s].iloc[:, 14].median() for s in ("induced", "reduced")}
ev = pd.read_csv(ms("figure work", "AUC filter direction", "data", "s3E_named_genes_values_20261026.csv"))
assert list(ev.gene) == list(E.gene)
# the placed E printed the CSV's peak, rounded twice (3 dp in S3_plus_genes_r2.csv, then 2 dp; worst case 0.0055 off)
# vs the workbook's full value: HSPA1A's 1.615080 printed as 1.61. Drawn here from the full value, so it reads 1.62.
assert np.abs(E.iloc[:, 1].values - ev.peak_log2FC.values).max() <= 0.0055 + 1e-9 and (E.iloc[:, 2].values == ev.cluster.values).all()
CHG = [(g, a, b) for g, a, b in zip(E.gene, ev.peak_log2FC, E.iloc[:, 1]) if abs(round(b, 2) - a) > 1e-9]
print("E peaks that print differently from the placed page (double rounding there):", ["%s %.2f -> %.2f" % (g, a, b) for g, a, b in CHG])
assert np.abs(E.iloc[:, 3:6].values - ev[["q_Infection", "q_Viral RNA/cell", "q_Time"]].values).max() < 1e-12
print("checks: A 225/39/3 and 141/42/1; B 64,128 comparisons, 1 at the threshold; D medians and rho (%+.2f, %+.2f); E equals "
      "s3E_named_genes_values_20261026.csv" % (RHO["induced"], RHO["reduced"]))

def dec_log(ax, axis, ticks):
    lab = [format(int(t), ",") if t >= 1 else ("%g" % t) for t in ticks]
    (ax.set_yticks if axis == "y" else ax.set_xticks)(ticks)
    (ax.set_yticklabels if axis == "y" else ax.set_xticklabels)(lab)
    (ax.yaxis if axis == "y" else ax.xaxis).set_minor_locator(plt.NullLocator())

H = 8.72
fig, ax_in = page(H)
banner(fig, H, "Figure S3 · Direction of the scRNA-seq AUC gene selection filter")

# A
yA = H - 0.75 - 1.55
axA = ax_in(0.62, yA, 2.55, 1.55)
bars = [(int(A.iloc[0, 0]), int(A.iloc[0, 1]), 1.0), (int(A.iloc[1, 0]), int(A.iloc[1, 1]), 0.45)]
wb = 0.34
for i, col in enumerate((UP, DN)):
    for j, (nu, nd, al) in enumerate(bars):
        x = i + (j - 0.5) * wb; n = (nu, nd)[i]
        axA.bar([x], [n], width=wb * 0.95, color=col, lw=0, alpha=al)
        axA.text(x, n + 3, str(n), ha="center", va="bottom", fontsize=8)
axA.set_xticks([0, 1]); axA.set_xticklabels(["induced", "reduced"]); axA.tick_params(axis="x", length=0)
axA.set_ylabel("genes passing the filter"); axA.set_ylim(0, 290); axA.set_xlim(-0.5, 1.75)
axA.legend(handles=[Line2D([], [], color="#555555", lw=5, label="AUC (summed)"),
                    Line2D([], [], color="#555555", lw=5, alpha=0.45, label="AUC per 1,000 cells\n(used here)")],
           frameon=False, loc="upper right", bbox_to_anchor=(1.02, 1.02), borderaxespad=0, handlelength=1.2, labelspacing=0.6)
letter(fig, H, "A", 0.08, H - 0.42)

# B
axB = ax_in(4.25, yA, 2.65, 1.55)
bins = np.linspace(0, 1.4, 71)
axB.hist(np.abs(v), bins=bins, color="#9e9e9e", lw=0)
axB.set_yscale("log"); hmax = np.histogram(np.abs(v), bins=bins)[0].max()
axB.set_ylim(0.6, hmax * 60)
axB.plot([1, 1], [0.6, hmax * 2], color="black", lw=1.1, ls=(0, (4, 3)))
dec_log(axB, "y", [1, 100, 10000])
axB.set_xlabel("|log2 fold change| between replicates")
axB.set_ylabel("gene × condition\ncomparisons")
axB.text(0.99, 0.99, "threshold used by the filter\n1 of %s comparisons reach it" % format(len(v), ","), transform=axB.transAxes,
         ha="right", va="top", fontsize=8)
letter(fig, H, "B", 3.45, H - 0.42)

# C
yC = yA - 0.82 - 1.75
axC = ax_in(0.62, yC, 2.75, 1.75)
for s, col, lab in (("induced", UP, "induced (141)"), ("reduced", DN, "reduced (42)"), ("both directions", BOTH, "both (1)")):
    g = CD[CD.set == s]
    axC.scatter(g.iloc[:, 2], g.iloc[:, 3], s=10, facecolors="none", edgecolors=col, linewidths=0.8, label=lab)
axC.set_xscale("log"); axC.set_xlim(1, 1000); dec_log(axC, "x", [1, 10, 100, 1000])
for yy in (1, -1):
    axC.axhline(yy, color="black", lw=0.8, ls=(0, (4, 3)))
axC.set_ylim(-2.2, 6.0)
axC.set_xlabel("expression in mock (AUC per 1,000 cells)")
axC.set_ylabel("largest log2 fold\nchange vs mock")
axC.legend(frameon=False, loc="upper right", handletextpad=0.2, borderaxespad=0.1)
letter(fig, H, "C", 0.08, yA - 0.5)

# D
axD = ax_in(4.25, yC, 2.65, 1.75)
xs = np.array([0, 1, 2, 3, 4.6, 5.6])
for s, col in (("induced", UP), ("reduced", DN)):
    M = CD[CD.set == s][DC].values
    for part in ([0, 1, 2, 3], [4, 5]):
        for row in M:
            axD.plot(xs[part], row[part], color=col, lw=0.4, alpha=0.18, solid_capstyle="round")
        axD.plot(xs[part], np.median(M, axis=0)[part], color=DARK[col], lw=1.8, zorder=3)
axD.axvline(3.8, color="#999999", lw=0.8, ls=(0, (2, 2)))
axD.axhline(0, color="black", lw=0.8)
axD.set_xticks(xs); axD.set_xticklabels(ORDER, rotation=30, ha="right", rotation_mode="anchor")
axD.set_ylabel("log2 fold change vs mock\n(AUC per 1,000 cells)")
axD.set_ylim(-2.6, 4.6); axD.set_xlim(-0.3, 5.9)
axD.text(0.03, 0.99, "median Spearman, mock to 90 min:\ninduced %+.2f · reduced %+.2f" % (RHO["induced"], RHO["reduced"]),
         transform=axD.transAxes, fontsize=8, va="top")
letter(fig, H, "D", 3.45, yA - 0.5)

# E: the table, in inches
yEtop = yC - 0.82
letter(fig, H, "E", 0.08, yEtop + 0.05)
axE = fig.add_axes([0, 0, 1, 1]); axE.axis("off"); axE.set_xlim(0, 7.0); axE.set_ylim(0, H)
COLX = [0.35, 1.75, 2.45, 3.1, 4.55, 5.95]         # gene | log2 FC (right) | cluster (right) | three p (left)
HEAD = ["gene", "log2 FC", "cluster", "PV-stock exposure", "Viral RNA/cell", "Time"]
y0 = yEtop - 0.05
axE.text(COLX[0], y0, "peak log2 FC vs mock, and cluster", ha="left", va="top", fontsize=8)
axE.text(COLX[3], y0, "BH-adjusted $\\mathit{p}$ (fixed effects, Fig. 4)", ha="left", va="top", fontsize=8)
yh = y0 - 0.25
for x, lab, ha in zip(COLX, HEAD, ["left", "right", "right", "left", "left", "left"]):
    axE.text(x, yh, lab, ha=ha, va="top", fontsize=8)
axE.plot([0.3, 6.9], [yh - 0.19] * 2, color="black", lw=0.7)
RH = 0.168
fig.canvas.draw(); R = fig.canvas.get_renderer()
def ptext(x, y, q, bold):
    w = "bold" if bold else "normal"
    if q >= 0.1: return axE.text(x, y, "%.2f" % q, ha="left", va="baseline", fontsize=8, fontweight=w)
    if q >= 0.001: return axE.text(x, y, "%.3f" % q, ha="left", va="baseline", fontsize=8, fontweight=w)
    e = int(np.floor(np.log10(q)))
    t = axE.text(x, y, "%.0f×10" % (q / 10 ** e), ha="left", va="baseline", fontsize=8, fontweight=w)
    bb = t.get_window_extent(renderer=R).transformed(axE.transData.inverted())
    axE.text(bb.x1 + 0.01, y + 0.045, "−%d" % -e, ha="left", va="baseline", fontsize=8, fontweight=w)
for i, r in E.iterrows():
    y = yh - 0.19 - 0.06 - (i + 1) * RH + 0.04
    axE.text(COLX[0], y, r.gene, ha="left", va="baseline", fontsize=8, style="italic")
    axE.text(COLX[1], y, "%+.2f" % r.iloc[1], ha="right", va="baseline", fontsize=8)
    axE.text(COLX[2], y, "%d" % r.iloc[2], ha="right", va="baseline", fontsize=8)
    for k in range(3):
        q = float(r.iloc[3 + k]); ptext(COLX[3 + k], y, q, q < 0.05)
yb = yh - 0.19 - 0.06 - (len(E) + 0.45) * RH + 0.04
axE.plot([0.3, 6.9], [yb] * 2, color="black", lw=0.7)
axE.text(0.35, yb - 0.08, "Genes named in Figures 3 and 4, and other selected genes; cluster as in Fig. 4A. All 142 modeled genes, "
         "with their fold changes\nand $\\mathit{p}$ values, are in Table S1. Bold: $\\mathit{p}$ < 0.05 after Benjamini–Hochberg correction across the 142.",
         ha="left", va="top", fontsize=8, linespacing=1.3)
print("E ends %.2f in above the page bottom" % (yb - 0.08 - 0.3))
assert yb - 0.08 - 0.3 > 0.1

save(fig, os.path.join(HERE, "Figure S3"))
print("wrote Figure S3.{pdf,svg,png}")
