#!/usr/bin/env python3
""", part 2: (a) per-gene x condition correlation of gene vs PV (Sanity) after removing log total UMIs from both (within each sample, then the
median across the condition's samples), added to the summary; (b) FOS and EGR1 drafts in collaborator's forms. Sanity's value for a zero-count cell is
set by the cell's total UMIs (Spearman -1.000 within every sample; 01d_cellsize_check.out.txt), so zero-count cells are drawn apart (grey).
  python3 03_partial_and_plots.py | tee 03_partial_and_plots.out.txt -> rg15_gene_condition_summary.csv (+ partial), rg15_{FOS,EGR1}.{png,pdf}
"""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib import font_manager
from scipy.stats import spearmanr
FONT = "Arial" if "Arial" in {f.name for f in font_manager.fontManager.ttflist} else "Liberation Sans"
plt.rcParams.update({"font.family": FONT, "font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6,
                     "pdf.fonttype": 42, "axes.edgecolor": "#555555", "xtick.color": "#555555", "ytick.color": "#555555"})
D = pd.read_csv("rg15_per_cell_23genes.csv.gz"); lt = pd.read_csv("cell_log_total.csv.gz").set_index("key").log_total
D["log_total"] = lt.loc[(D["sample"] + "|" + D.barcode).values].values
S = pd.read_csv("rg15_gene_condition_summary.csv")
G = sorted({c[:-7] for c in D.columns if c.endswith("_sanity") and c != "PV_sanity"})
def resid(y, x): return y - np.polyval(np.polyfit(x, y, 1), x)
part = {}
for g in G:
    for cond, dc in list(D.groupby("condition", sort=False)) + [("all infected", D[D.condition != "mock"])]:
        part[(g, cond)] = np.median([spearmanr(resid(d.PV_sanity.values, d.log_total.values), resid(d[g + "_sanity"].values, d.log_total.values))[0]
                                     for _, d in dc.groupby("sample")])
S["spearman_rho_cellsize_adjusted_within_sample"] = [round(part[(g, c)], 4) for g, c in zip(S.gene, S.condition)]
S.to_csv("rg15_gene_condition_summary.csv", index=False)
x = S[S.condition == "all infected"].set_index("gene")
print("all infected: within-sample rho after removing cell size (median of 10 samples); raw pooled rho for comparison")
for g, r in x.sort_values("spearman_rho_cellsize_adjusted_within_sample").iterrows():
    print("  %-10s adjusted %+.3f | pooled raw %+.3f | Fig 3 %+.3f" % (g, r.spearman_rho_cellsize_adjusted_within_sample, r.spearman_rho, r.fig3_viral_rna_coef))
# plots: collaborator's side-by-side, mock | 60 min | 60+60 min; x = PV (log2 of its transcription quotient), y = gene log2 fold change vs the mock mean
BLUE, GREY = "#2a78d6", "#b9b8b3"
for g in ("FOS", "EGR1"):
    mm = D.loc[D.condition == "mock", g + "_sanity"].mean()
    fig, axes = plt.subplots(2, 3, figsize=(7.2, 4.6), gridspec_kw={"height_ratios": [2.2, 1]}, sharex="row")
    for j, cond in enumerate(["mock", "60 min", "60+60 min"]):
        d = D[D.condition == cond]; z = d[g + "_umi"] == 0
        xv = d.PV_sanity / np.log(2); yv = (d[g + "_sanity"] - mm) / np.log(2)
        ax = axes[0, j]
        ax.scatter(xv[z], yv[z], s=3, c=GREY, lw=0, alpha=0.6, label="0 UMI of %s" % g, rasterized=True)
        ax.scatter(xv[~z], yv[~z], s=3, c=BLUE, lw=0, alpha=0.6, label="≥ 1 UMI", rasterized=True)
        ax.axhline(0, color="#888888", lw=0.5, ls=(0, (3, 2)))
        r_adj = S[(S.gene == g) & (S.condition == cond)].spearman_rho_cellsize_adjusted_within_sample.iloc[0]
        ax.set_title("%s  (n %d; %.0f%% expressing)\nρ, cell size removed: %+.2f" % (cond, len(d), 100 * (~z).mean(), r_adj), fontsize=7.5)
        if j == 0: ax.set_ylabel("%s, log$_2$ fold change vs mock mean" % g)
        ax.set_xlabel("viral RNA per cell (log$_2$ Sanity quotient)")
        ax2 = axes[1, j]; bins = np.linspace(-6, 6, 49)
        ax2.hist(yv[z], bins=bins, color=GREY, label="0 UMI"); ax2.hist(yv[~z], bins=bins, color=BLUE, alpha=0.85, label="≥ 1 UMI")
        ax2.set_xlabel("%s, log$_2$ fold change vs mock mean" % g); ax2.set_ylabel("cells" if j == 0 else "")
    axes[0, 2].legend(frameon=False, fontsize=7, markerscale=3, loc="upper right")
    fig.suptitle("%s against viral RNA per cell, Sanity values (draft for co-author; grey = cells with no %s UMI, placed by cell size)" % (g, g), fontsize=8)
    fig.tight_layout(); fig.savefig("rg15_%s.png" % g, dpi=200); fig.savefig("rg15_%s.pdf" % g); plt.close(fig)
    print("wrote rg15_%s.{png,pdf}" % g)
