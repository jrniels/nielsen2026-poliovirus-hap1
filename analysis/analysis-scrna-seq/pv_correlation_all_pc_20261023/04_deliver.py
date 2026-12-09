"""collaborator's deliverable (depth-held correlation, author 10-23): workbook + two figures from 01 (plain) and 03 (depth held).
Chromosome per gene: gene_chromosome.tsv (protein-coding genes of../ref/genome.primary.gtf; PAR genes carry chrX;chrY).
X-linked check: Fisher's exact test of chrX share among depth-held BH < 0.05 genes, positive and negative, against all genes tested.
Outputs: expt3_viral_rna_correlation_all_protein_coding.xlsx, pv_correlation_volcano.{png,pdf}, pv_correlation_replicates.{png,pdf}."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib import font_manager
from scipy.stats import fisher_exact, pearsonr
FONT = "Arial" if "Arial" in {f.name for f in font_manager.fontManager.ttflist} else "Liberation Sans"
plt.rcParams.update({"font.family": FONT, "font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6,
                     "pdf.fonttype": 42, "axes.edgecolor": "#555555", "xtick.color": "#555555", "ytick.color": "#555555"})
INK, GREY, BLUE, ORANGE = "#0b0b0b", "#c3c2b7", "#2a78d6", "#eb6834"
K = ["mock", "30 min", "60 min", "90 min", "60+30 min", "60+60 min"]
P = pd.read_csv("pv_spearman_all_protein_coding.csv"); D = pd.read_csv("pv_partial_spearman_depth.csv")
assert (P.gene == D.gene).all()
ch = pd.read_csv("gene_chromosome.tsv", sep="\t", header=None, names=["gene", "chr"]).groupby("gene").chr.agg(lambda s: ";".join(sorted(s)))
chrom = P.gene.map(ch).fillna(""); isX = chrom.str.contains("chrX").values
print("genes with a chromosome: %d of %d | chrX: %d" % ((chrom != "").sum(), len(P), isX.sum()))

# X-linked check
for k in ["60 min", "60+60 min"]:
    t = D[k + " BH"].notna().values; r = D[k + " partial_rho"].values; s = (D[k + " BH"] < .05).values
    for lab, m in [("positive", s & (r > 0)), ("negative", s & (r < 0))]:
        a_ = (m & isX).sum(); b_ = (m & ~isX).sum(); c_ = (t & ~m & isX).sum(); d_ = (t & ~m & ~isX).sum()
        print("%-9s %s, BH<0.05: %d of %d on chrX (all tested: %.1f%%) | Fisher OR %.1f, p %.2g"
              % (k, lab, a_, a_ + b_, 100 * isX[t].mean(), *fisher_exact([[a_, b_], [c_, d_]])))

# workbook
lead = pd.DataFrame({"gene": P.gene, "chromosome": chrom, "one of the 142 induced genes": P.in_142,
                     "Fig 3 viral RNA/cell significant (BH < 0.05)": P.fig3_viral_rna_sig})
main, plain = lead.copy(), lead.copy()
for k in K:
    main[k + " | % cells expressing"] = P[k + " pct_cells_expressing"]
    main[k + " | rho, depth held"] = D[k + " partial_rho"]; main[k + " | p"] = D[k + " p"]; main[k + " | BH"] = D[k + " BH"]
    main[k + " | rho rep a"] = D[k + " partial_rho rep_a"]; main[k + " | rho rep b"] = D[k + " partial_rho rep_b"]
    plain[k + " | rho, no depth term"] = P[k + " rho"]; plain[k + " | BH"] = P[k + " BH"]
    plain[k + " | rho rep a"] = P[k + " rho rep_a"]; plain[k + " | rho rep b"] = P[k + " rho rep_b"]
main = main.sort_values("60 min | BH", na_position="last")
plain = plain.loc[main.index]
nsig = {k: ((D[k + " BH"] < .05).sum(), (P[k + " BH"] < .05).sum()) for k in K}
readme = [
 "Per-cell correlation of every protein-coding gene with poliovirus RNA (PV_genome), scRNA-seq experiment 3",
 "",
 "Cells: the 17,476 cells passing QC (< 70,000 UMIs, < 10% mitochondrial reads, >= 500 genes detected). Per condition: mock 2,932, 30 min 2,727, 60 min 2,909, 90 min (60 min + 30 min GuHCl) 2,790, 60+30 min 2,633, 60+60 min 3,485; two samples (rep a, rep b) per condition.",
 "Genes: the 18,902 protein-coding genes in the dataset. A gene detected in no cell of a condition has no correlation there (blank).",
 "Values: log1p of counts per 10,000 for both the gene and PV_genome. PV_genome is at most 0.2% of any cell's UMIs, so it does not distort the per-10,000 scaling.",
 "",
 "Main sheet - depth held: Spearman correlation of gene with PV_genome with sequencing depth held fixed (partial Spearman: ranks of gene, PV_genome and log total UMIs per cell; gene and PV_genome ranks each regressed on the depth rank; correlation of the residuals). Depth is the number of UMIs counted in each droplet, the same number used to scale every cell to per 10,000.",
 "Why depth is held: without it, PV_genome per 10,000 falls as depth rises (Spearman -0.10 to -0.19 in the infected conditions), and across genes each gene's correlation with PV_genome mirrors its correlation with depth (r -0.47 to -0.67). Unadjusted, thousands of genes appear correlated, mostly negatively, including in the mock control.",
 "Significant genes (BH < 0.05), depth held / no depth term: " + "; ".join("%s %d / %d" % (k, *nsig[k]) for k in K) + ".",
 "Mock is the control: PV_genome is detected in 13% of mock cells (ambient RNA).",
 "p: two-sided, t-distribution on n - 3 degrees of freedom (n - 2 without the depth term). BH: Benjamini-Hochberg within each condition, across the genes with a correlation there.",
 "rho rep a / rep b: the same correlation computed within each sample separately, as a reproducibility check.",
 "",
 "Second sheet - no depth term: plain Spearman, for comparison.",
 "Rows are sorted by the 60 min BH (depth held). Chromosome: from the GRCh38 annotation (GENCODE/Ensembl); genes in the pseudoautosomal region carry chrX;chrY.",
 "",
 "These are descriptive per-cell correlations. Fig 3's viral RNA/cell effect is a separate test: a mixed model on Sanity-normalised values in infected cells, with sample as a random effect, on the 142 induced genes.",
]
with pd.ExcelWriter("expt3_viral_rna_correlation_all_protein_coding.xlsx", engine="openpyxl") as w:
    pd.DataFrame({"README": readme}).to_excel(w, sheet_name="README", index=False)
    main.to_excel(w, sheet_name="depth held (main)", index=False)
    plain.to_excel(w, sheet_name="no depth term", index=False)
print("workbook: %d genes x %d / %d columns" % (len(main), main.shape[1], plain.shape[1]))

# figure 1: volcano, mock | 60 min | 60+60 min
in142 = P.in_142.values
fig, axs = plt.subplots(1, 4, figsize=(8.4, 2.8), gridspec_kw={"width_ratios": [0.55, 1, 1, 1]})
lax, axes = axs[0], axs[1:]
for ax in axes[1:]: ax.sharex(axes[0])
for ax, k in zip(axes, ["mock", "60 min", "60+60 min"]):
    r = D[k + " partial_rho"].values; q = D[k + " BH"].values; ok = np.isfinite(r); y = -np.log10(q)
    s = ok & (q < .05)
    ax.scatter(r[ok & ~s], y[ok & ~s], s=3, c=GREY, lw=0, rasterized=True)
    ax.scatter(r[s & ~isX], y[s & ~isX], s=8, c=INK, lw=0)
    ax.scatter(r[s & isX], y[s & isX], s=8, c=ORANGE, lw=0)
    ax.scatter(r[ok & in142], y[ok & in142], s=14, facecolors="none", edgecolors=BLUE, lw=0.7)
    ax.axhline(-np.log10(.05), color="#898781", lw=0.5, ls="--")
    for side in (r > 0, r < 0):  # top 3 per side; labels near the same height are stacked
        placed = []
        for i in [i for i in np.argsort(q) if side[i] and s[i]][:3]:
            dy = -8 * sum(abs(y[i] - yy) < 0.25 for yy in placed); placed.append(y[i])
            ax.annotate(P.gene[i], (r[i], y[i]), xytext=(4, dy), textcoords="offset points", fontsize=6, color="#52514e", va="center")
    ax.set_title("%s  (%d gene%s BH < 0.05)" % (k, s.sum(), "" if s.sum() == 1 else "s"), fontsize=8)
    ax.set_xlabel("Spearman ρ with viral RNA, depth held")
axes[0].set_ylabel("−log10 BH")
lax.axis("off")
lax.scatter([], [], s=12, c=GREY, lw=0, label="not significant")
lax.scatter([], [], s=12, c=INK, lw=0, label="BH < 0.05")
lax.scatter([], [], s=12, c=ORANGE, lw=0, label="BH < 0.05, X-linked")
lax.scatter([], [], s=18, facecolors="none", edgecolors=BLUE, lw=0.8, label="one of the 142")
lax.plot([], [], color="#898781", lw=0.5, ls="--", label="BH = 0.05")
lax.legend(frameon=False, fontsize=6.5, loc="center left", handletextpad=0.3, labelspacing=1.0)
fig.tight_layout(); [fig.savefig("pv_correlation_volcano." + e, dpi=300) for e in ("png", "pdf")]; plt.close(fig)

# figure 2: replicate a vs b, genes expressed in >= 10% of the condition's cells
fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6), sharex=True, sharey=True)
for ax, k in zip(axes, ["mock", "60 min", "60+60 min"]):
    a_, b_ = D[k + " partial_rho rep_a"].values, D[k + " partial_rho rep_b"].values
    m = (P[k + " pct_cells_expressing"].values >= 10) & np.isfinite(a_) & np.isfinite(b_); s = m & (D[k + " BH"].values < .05)
    ax.scatter(a_[m & ~s], b_[m & ~s], s=3, c=GREY, lw=0, rasterized=True)
    ax.scatter(a_[s], b_[s], s=8, c=INK, lw=0)
    ax.axhline(0, color="#c3c2b7", lw=0.5); ax.axvline(0, color="#c3c2b7", lw=0.5)
    ax.set_title(k, fontsize=8); ax.set_xlabel("ρ, rep a (depth held)")
    ax.text(0.03, 0.97, "r = %.2f\n%d genes" % (pearsonr(a_[m], b_[m])[0], m.sum()), transform=ax.transAxes, va="top", fontsize=7)
    print("%-9s replicate agreement, genes in >= 10%% of cells: r %.3f (n %d); BH<0.05 genes, same sign in both reps: %d of %d"
          % (k, pearsonr(a_[m], b_[m])[0], m.sum(), (np.sign(a_[s]) == np.sign(b_[s])).sum(), s.sum()))
axes[0].set_ylabel("ρ, rep b (depth held)")
fig.tight_layout(); [fig.savefig("pv_correlation_replicates." + e, dpi=300) for e in ("png", "pdf")]; plt.close(fig)
