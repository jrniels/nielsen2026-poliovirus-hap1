#!/usr/bin/env python3
"""
What a bulk measurement cannot see: for each of the 142, how much of the induction is more cells expressing
(prevalence) and how much is more expression per expressing cell (intensity). Draft panel for the "why not bulk"
argument; not placed.

Written 2026-09-28 (Chicago) by Claude at author's request. author's point: Fig 3C shows the
how-many-cells effect less clearly than it could, and FOS (few cells in mock) and IER2 (many cells in mock)
differ in exactly this way.

DECOMPOSITION (exact): mean lognorm per cell = prevalence x mean among expressing cells, so
  log2(mean_c / mean_mock) = log2(prev_c / prev_mock) + log2(int_c / int_mock).
"Expressing" = lognorm > 0, i.e. at least one UMI. Peak condition = the condition with the largest change in mean
(the per-cell AUC's peak). Pseudobulk log2FC from 02_edger.R at the same condition.

OUTPUTS: prevalence_intensity_142.csv, draft_why_not_bulk.{pdf,png}
  python3 04_prevalence_vs_intensity.py | tee 04_prevalence_vs_intensity.out.txt
"""
import os

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams.update({"font.family": "Arial", "font.size": 6.5, "axes.linewidth": 0.7, "svg.fonttype": "none",
                     "pdf.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False,
                     "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic",
                     "mathtext.bf": "Arial:bold"})
HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["mock", "30/0", "60/0", "60/30 guhcl", "60/30 medium", "60/60 medium"]
NAME = ["Mock", "30 min", "60 min", "90 min", "60 + 30 min", "60 + 60 min"]
EK = dict(zip(ORDER[1:], ["m30", "m60", "m90", "m60p30", "m60p60"]))
# the scRNA-seq figures' condition colours: viridisLite::magma(6), mock palest, 60 + 60 min black (scrna_panels.py)
COL = list(reversed(["#000004", "#3B0F70", "#8C2981", "#DE4968", "#FE9F6D", "#FCFDBF"]))
SHOW = ["FOS", "EGR1", "IER2"]

auc = pd.read_csv(os.path.join(HERE, "auc_all_genes.csv"), index_col=0)
s142 = list(auc.index[auc["in the 142"]])
ed = pd.read_csv(os.path.join(HERE, "edger_condition.csv")).set_index("gene")

a = ad.read_h5ad("./expt3.h5ad", backed="r")
cond = a.obs["condition"].astype(str).values
X = a.layers["lognorm"].tocsc()
idx = {g: i for i, g in enumerate(a.var_names)}

rows, per = [], {}
for g in s142:
    col = X[:, idx[g]].toarray().ravel().astype(np.float64)
    P, I, M = {}, {}, {}
    for c in ORDER:
        v = col[cond == c]
        P[c] = (v > 0).mean()
        I[c] = v[v > 0].mean() if (v > 0).any() else 0.0
        M[c] = v.mean()
    per[g] = (P, I)
    pk = max(ORDER[1:], key=lambda c: M[c] / M["mock"])
    dp, di = np.log2(P[pk] / P["mock"]), np.log2(I[pk] / I["mock"])
    assert abs(dp + di - np.log2(M[pk] / M["mock"])) < 1e-9
    rows.append({"gene": g, "peak condition": NAME[ORDER.index(pk)],
                 "% expressing, mock": round(100 * P["mock"], 1), "% expressing, peak": round(100 * P[pk], 1),
                 "mean among expressing, mock": round(I["mock"], 3), "mean among expressing, peak": round(I[pk], 3),
                 "log2 change in mean": round(dp + di, 3), "from prevalence": round(dp, 3),
                 "from intensity": round(di, 3), "prevalence share": round(dp / (dp + di), 3),
                 "pseudobulk log2FC at peak": round(ed.loc[g, "logFC_" + EK[pk]], 3)})
T = pd.DataFrame(rows).set_index("gene").sort_values("% expressing, mock")
T.to_csv(os.path.join(HERE, "prevalence_intensity_142.csv"))

share = T["prevalence share"]
print("the 142: prevalence is the larger term in %d (%.0f%%); median share %.2f"
      % ((share > 0.5).sum(), 100 * (share > 0.5).mean(), share.median()))
print("%% expressing in mock: median %.0f%%, range %.1f–%.1f%%" % (T["% expressing, mock"].median(),
      T["% expressing, mock"].min(), T["% expressing, mock"].max()))
print("intensity-led genes (share <= 0.5): %s" % ", ".join(T.index[share <= 0.5]))
for g in SHOW:
    r = T.loc[g]
    print("%-5s %4.0f%% -> %4.0f%% of cells; among expressing %.2f -> %.2f | log2 change %.2f = %.2f prevalence + "
          "%.2f intensity | pseudobulk log2FC %.2f"
          % (g, r["% expressing, mock"], r["% expressing, peak"], r["mean among expressing, mock"],
             r["mean among expressing, peak"], r["log2 change in mean"], r["from prevalence"], r["from intensity"],
             r["pseudobulk log2FC at peak"]))

# ---------------------------------------------------------------- draft panel
fig = plt.figure(figsize=(7.0, 2.4))
x = np.arange(len(ORDER))
# A, B: the three genes, % expressing and level among expressing, by condition
axA = fig.add_axes([0.07, 0.24, 0.21, 0.64])
axB = fig.add_axes([0.40, 0.24, 0.21, 0.64])
mk = {"FOS": "o", "EGR1": "s", "IER2": "^"}
for g in SHOW:
    P, I = per[g]
    axA.plot(x, [100 * P[c] for c in ORDER], "-", color="0.35", lw=0.8, zorder=1)
    axA.scatter(x, [100 * P[c] for c in ORDER], c=COL, marker=mk[g], s=22, edgecolors="k", linewidths=0.5, zorder=2)
    axA.text(x[-1] + 0.4, 100 * P[ORDER[-1]], g, va="center", fontsize=6, fontweight="bold")
    axB.plot(x, [I[c] for c in ORDER], "-", color="0.35", lw=0.8, zorder=1)
    axB.scatter(x, [I[c] for c in ORDER], c=COL, marker=mk[g], s=22, edgecolors="k", linewidths=0.5, zorder=2)
    axB.text(x[-1] + 0.4, I[ORDER[-1]], g, va="center", fontsize=6, fontweight="bold")
for ax, yl in ((axA, "% of cells expressing"), (axB, "mean among expressing cells\n(log-normalized)")):
    ax.set_xticks(x)
    ax.set_xticklabels(NAME, rotation=45, ha="right", fontsize=5.5)
    ax.set_xlim(-0.4, len(ORDER) + 0.6)
    ax.spines["bottom"].set_bounds(0, len(ORDER) - 1)
    ax.set_ylabel(yl)
axA.set_ylim(0, 100)
axB.set_ylim(0, 1.8)
axA.set_title("how many cells", fontsize=6.5, loc="left")
axB.set_title("how much per cell", fontsize=6.5, loc="left")

# C: all 142, share of mock cells already expressing against how the change splits
axC = fig.add_axes([0.73, 0.24, 0.20, 0.64])
axK = fig.add_axes([0.945, 0.24, 0.008, 0.64])
sc = axC.scatter(T["% expressing, mock"], T["from prevalence"], s=7, c=T["from intensity"], cmap="viridis",
                 vmin=0, vmax=0.8, edgecolors="none")
for g in SHOW:
    axC.scatter(T.loc[g, "% expressing, mock"], T.loc[g, "from prevalence"], s=20, facecolors="none",
                edgecolors="r", linewidths=0.8)
    axC.annotate(g, (T.loc[g, "% expressing, mock"], T.loc[g, "from prevalence"]), xytext=(4, 3),
                 textcoords="offset points", fontsize=6, fontweight="bold")
axC.set_xlabel("% of mock cells expressing")
axC.set_ylabel("log$_2$ change from\nmore cells expressing")
axC.set_xlim(0, 70)
axC.set_title("the 142 genes", fontsize=6.5, loc="left")
cb = fig.colorbar(sc, cax=axK)
cb.set_label("log$_2$ change from\nlevel per cell", fontsize=5.5)
cb.ax.tick_params(labelsize=5.5)
for ax, L in ((axA, "A"), (axB, "B"), (axC, "C")):
    ax.text(-0.30, 1.08, L, transform=ax.transAxes, fontsize=9, fontweight="bold")
fig.savefig(os.path.join(HERE, "draft_why_not_bulk.pdf"))
fig.savefig(os.path.join(HERE, "draft_why_not_bulk.png"), dpi=300)
print("wrote prevalence_intensity_142.csv, draft_why_not_bulk.{pdf,png}")
