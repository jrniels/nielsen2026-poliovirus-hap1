"""collaborator's variance deliverable from 02: workbook + two figures (mock | 60 min | 60+60 min).
Outputs: expt3_gene_variance_all_protein_coding.xlsx, variance_vs_mean.{png,pdf}, variance_vs_mock.{png,pdf}."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib import font_manager
FONT = "Arial" if "Arial" in {f.name for f in font_manager.fontManager.ttflist} else "Liberation Sans"
plt.rcParams.update({"font.family": FONT, "font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6,
                     "pdf.fonttype": 42, "axes.edgecolor": "#555555", "xtick.color": "#555555", "ytick.color": "#555555"})
INK, GREY, LIGHT, BLUE = "#52514e", "#a9a89f", "#e1e0d9", "#2a78d6"
COND = {"mock": ["mock_a", "mock_b"], "60 min": ["60_0_a", "60_0_b"], "60+60 min": ["60_60_medium_a", "60_60_medium_b"]}
O = pd.read_csv("sanity_variance_protein_coding.csv"); i142 = O.in_142.values

# figure 1: variance against mean expression, per condition
fig, axs = plt.subplots(1, 4, figsize=(8.4, 2.7), gridspec_kw={"width_ratios": [0.62, 1, 1, 1]})
lax, axes = axs[0], axs[1:]
for ax in axes[1:]: ax.sharex(axes[0]); ax.sharey(axes[0])
for ax, c in zip(axes, COND):
    x = O[c + " mu"] / np.log(10); y = O[c + " variance"]; inf = O[c + " informative both reps"].values; ok = y.notna().values
    ax.scatter(x[ok & ~inf], y[ok & ~inf], s=2, c=LIGHT, lw=0, rasterized=True)
    ax.scatter(x[inf & ~i142], y[inf & ~i142], s=2, c=GREY, lw=0, rasterized=True)
    ax.scatter(x[inf & i142], y[inf & i142], s=9, c=BLUE, lw=0)
    ax.set_yscale("log"); ax.set_title("%s\n%s genes, %s reliable" % (c, format(ok.sum(), ","), format(inf.sum(), ",")), fontsize=8)
    ax.set_xlabel("mean expression, log10 fraction of mRNA")
axes[0].set_ylabel("cell-to-cell variance (Sanity)")
for ax in axes[1:]: ax.tick_params(labelleft=False)
lax.axis("off")
for c_, lab in [(GREY, "reliable variance"), (LIGHT, "detected in too few cells\nfor a reliable variance"), (BLUE, "one of the 142\n(reliable variance)")]:
    lax.scatter([], [], s=12, c=c_, lw=0, label=lab)
lax.legend(frameon=False, fontsize=6.5, loc="center left", handletextpad=0.3, labelspacing=1.0)
fig.tight_layout(); [fig.savefig("variance_vs_mean." + e, dpi=300) for e in ("png", "pdf")]; plt.close(fig)

# figure 2: mock's replicates (the noise floor), then mock against 60 min and 60+60 min
pairs = [("mock_a variance", "mock_b variance", "mock rep a", "mock rep b", ["mock_a", "mock_b"]),
         ("mock variance", "60 min variance", "mock", "60 min", ["mock", "60 min"]),
         ("mock variance", "60+60 min variance", "mock", "60+60 min", ["mock", "60+60 min"])]
fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6), sharex=True, sharey=True)
for ax, (cx, cy, lx, ly, need) in zip(axes, pairs):
    m = np.ones(len(O), bool)
    for n in need: m &= O[(n + " informative") if n.endswith(("_a", "_b")) else (n + " informative both reps")].values
    x, y = O.loc[m, cx].values, O.loc[m, cy].values; r = np.log2(y / x); h = i142[m]
    ax.scatter(x[~h], y[~h], s=2, c=GREY, lw=0, rasterized=True); ax.scatter(x[h], y[h], s=9, c=BLUE, lw=0)
    hits = sorted([(yy, g_, xx, rr) for g_, xx, yy, rr in zip(O.gene[m][h], x[h], y[h], r[h]) if abs(rr) > 1], reverse=True)
    nu = nd = 0
    for yy, g_, xx, rr in hits:  # labels in a column, higher-variance hits upper left, lower-variance hits lower right
        if rr > 0: pos = (0.30, 0.66 - 0.065 * nu); nu += 1
        else: pos = (0.80, 0.30 - 0.065 * nd); nd += 1
        ax.annotate(g_, (xx, yy), xytext=pos, textcoords="axes fraction", fontsize=6, color=BLUE, ha="right" if rr > 0 else "left", va="center",
                    arrowprops=dict(arrowstyle="-", color=BLUE, lw=0.4, shrinkA=1, shrinkB=2))
        print("   %s: %s %.3f, %s %.3f (%+.2f log2)" % (g_, lx, xx, ly, yy, rr))
    lim = [0.01, 20]; ax.plot(lim, lim, c=INK, lw=0.5)
    for f in (2, 0.5): ax.plot(lim, [l * f for l in lim], c=INK, lw=0.5, ls="--")
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(lim); ax.set_ylim(lim)
    ax.set_xlabel("variance, " + lx); ax.set_ylabel("variance, " + ly)
    ax.text(0.03, 0.97, "%s genes\n> 2-fold: %d higher, %d lower\nthe 142 (blue): %d higher, %d lower" % (format(m.sum(), ","), (r > 1).sum(), (r < -1).sum(), (r[h] > 1).sum(), (r[h] < -1).sum()),
            transform=ax.transAxes, va="top", fontsize=6.5)
    print("%-11s vs %-11s n %5d | > 2-fold up %d, down %d | the 142: n %d, up %d, down %d" % (ly, lx, m.sum(), (r > 1).sum(), (r < -1).sum(), h.sum(), (r[h] > 1).sum(), (r[h] < -1).sum()))
fig.tight_layout(); [fig.savefig("variance_vs_mock." + e, dpi=300) for e in ("png", "pdf")]; plt.close(fig)

# workbook
W = O[["gene", "chromosome", "in_142"]].rename(columns={"in_142": "one of the 142 induced genes"})
for c, ss in COND.items():
    W[c + " | mean ln expression"] = O[c + " mu"].round(4); W[c + " | variance"] = O[c + " variance"].round(4)
    W[c + " | reliable variance in both reps"] = O[c + " informative both reps"]
for ss in COND.values():
    for s in ss:
        for k, lab in [("cells", "cells"), ("cells_detected", "cells with >= 1 UMI"), ("mu", "mean ln expression"), ("variance", "variance"),
                       ("ci_lo", "variance 95% CI low"), ("ci_hi", "variance 95% CI high")]:
            W[s + " | " + lab] = O[s + " " + k].round(4) if k not in ("cells", "cells_detected") else O[s + " " + k]
readme = [
 "Per-gene cell-to-cell variance of every protein-coding gene, scRNA-seq experiment 3: mock, 60 min and 60+60 min",
 "",
 "Cells: the 17,476 cells passing QC (< 70,000 UMIs, < 10% mitochondrial reads, >= 500 genes detected). Two samples per condition: mock_a 1,610 and mock_b 1,322; 60_0_a 1,470 and 60_0_b 1,439; 60_60_medium_a 1,930 and 60_60_medium_b 1,555.",
 "Method: Sanity v1.1.2 (Breda et al., Nat Biotechnol 2021) run on each sample's raw UMI counts, default settings with extended output; the same cells, input and settings as Fig 3's Sanity values, whose per-cell output it reproduces byte for byte.",
 "Mean ln expression: Sanity's mu, the mean over cells of the natural log of the gene's transcription quotient (its fraction of the cell's mRNA). -7 is about 1 in 1,100 transcripts; -12 about 1 in 160,000.",
 "Variance: Sanity's estimate of the true cell-to-cell variance of that log expression, with the Poisson noise of counting molecules removed (posterior mean over Sanity's grid of 116 values from 0.01 to 20). A variance of 1 means a typical cell sits about 2.7-fold above or below the gene's mean; 0.1 about 1.4-fold.",
 "95% CI: the 2.5th and 97.5th percentiles of Sanity's posterior over that grid.",
 "Reliable variance: the 95% CI spans less than 10-fold in both samples. Sanity returns a variance for every gene detected in a sample, but for genes detected in few cells the counts barely inform it and the value sits near 0.18; treat those as unknown, not as low.",
 "Condition values: the mean of the two samples. Genes absent from a sample's Sanity output had no UMI in that sample.",
 "Chromosome: from the GRCh38 annotation (GENCODE/Ensembl); genes in the pseudoautosomal region carry chrX;chrY.",
]
with pd.ExcelWriter("expt3_gene_variance_all_protein_coding.xlsx", engine="openpyxl") as w:
    pd.DataFrame({"README": readme}).to_excel(w, sheet_name="README", index=False)
    W.to_excel(w, sheet_name="variance", index=False)
print("workbook: %d genes x %d columns" % W.shape)
