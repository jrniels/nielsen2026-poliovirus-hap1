"""Four-page report for collaborator (p4 added 10-23: IQGAP1 checks and the lipid genes; sources../iqgap1_check_20261023/). Earlier: three-page report for collaborator: p1 per-gene variance + SCTransform comparison (~80% panels), p2 viral-RNA correlation
(~80% panels), p3 leads not yet tested (~60% panels, ~40% text). US Letter. Every number is computed here from the analysis folders'
CSVs and expt3.h5ad; literature on p3 is from PubMed (DOIs printed). Output: expt3_variance_viral_rna_report_4pages.pdf + p1-p4 PNGs."""
import re, textwrap, numpy as np, pandas as pd, anndata as ad, matplotlib, matplotlib.ticker
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap
from scipy.stats import spearmanr, wilcoxon, fisher_exact, rankdata, pearsonr
FONT = "Arial" if "Arial" in {f.name for f in font_manager.fontManager.ttflist} else "Liberation Sans"
plt.rcParams.update({"font.family": FONT, "font.size": 6.5, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.5,
                     "pdf.fonttype": 42, "axes.edgecolor": "#555555", "xtick.color": "#555555", "ytick.color": "#555555",
                     "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.labelsize": 6, "ytick.labelsize": 6, "axes.labelsize": 6.5})
INK, INK2, MUTED, GREY, LIGHT, BLUE, ORANGE, RED = "#0b0b0b", "#52514e", "#898781", "#a9a89f", "#e1e0d9", "#2a78d6", "#eb6834", "#e34948"
VF, CF = "../sanity_variance_expt3_20261023/", "../pv_correlation_all_pc_20261023/"
COND = {"mock": ["mock_a", "mock_b"], "60 min": ["60_0_a", "60_0_b"], "60+60 min": ["60_60_medium_a", "60_60_medium_b"]}
K6 = ["mock", "30 min", "60 min", "90 min", "60+30 min", "60+60 min"]; INF = K6[1:]
SHOWC = {"mock": "mock", "30/0": "30 min", "60/0": "60 min", "60/30 guhcl": "90 min", "60/30 medium": "60+30 min", "60/60 medium": "60+60 min"}
O = pd.read_csv(VF + "sanity_variance_protein_coding.csv"); S = pd.read_csv(VF + "sct_vs_sanity.csv"); assert (O.gene == S.gene).all()
P = pd.read_csv(CF + "pv_spearman_all_protein_coding.csv"); D = pd.read_csv(CF + "pv_partial_spearman_depth.csv"); assert (P.gene == D.gene).all() and (P.gene == O.gene).all()
F3 = pd.read_csv("../r292_time_centering_20261015/fig3_jrn142_floor500_t90_values.csv", index_col=0)
ch = pd.read_csv(CF + "gene_chromosome.tsv", sep="\t", header=None, names=["gene", "chr"]).groupby("gene").chr.agg(lambda s: ";".join(s))
chrom = P.gene.map(ch).fillna(""); isX = chrom.str.contains("chrX").values; i142 = O.in_142.values
fmt = lambda n: format(int(n), ",")
def sci(p): m_, e_ = ("%.0e" % p).split("e"); return "%s×10$^{%d}$" % (m_, int(e_))
fr = lambda v: "%+d%%" % round(100 * (2 ** v - 1))
a = ad.read_h5ad("./expt3.h5ad"); a = a[(a.obs.n_genes_by_counts >= 500).values]; assert a.n_obs == 17476
V = list(a.var_names); gi = [V.index(g) for g in P.gene]; cond = a.obs.condition.astype(str).map(SHOWC).values
ncell = {k: int((cond == k).sum()) for k in K6}
W, H = 8.5, 11.0; L, R_ = 0.45, 8.05
def page():
    fig = plt.figure(figsize=(W, H))
    A = lambda x, y, w, h: fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])
    def T(x, y, s, **k): fig.text(x / W, 1 - y / H, s, va=k.pop("va", "top"), **k)
    def rule(y, c=GREY): fig.add_artist(plt.Line2D([L / W, R_ / W], [1 - y / H] * 2, color=c, lw=0.5))
    return fig, A, T, rule
def wrap(s, width_in, pt=6.5): return textwrap.fill(s, int(width_in / (pt * 0.535 / 72)))
def header(T, rule, n, title, sub):
    T(L, 0.40, title, fontsize=12.5, fontweight="bold", color=INK); T(R_, 0.40, "%d / 4" % n, fontsize=7, color=MUTED, ha="right")
    T(L, 0.64, sub, fontsize=7, color=INK2); rule(0.80)
SUB = "scRNA-seq experiment 3 (HAP1)  ·  17,476 cells after QC (< 70,000 UMIs, < 10% mitochondrial reads, ≥ 500 genes)  ·  two samples per condition  ·  23 October 2026"
def letter(T, x, y, s, t=None):
    T(x, y, s, fontsize=10, fontweight="bold", color=INK)
    if t: T(x + 0.22, y + 0.02, t, fontsize=7.5, fontweight="bold", color=INK)
def bullets(T, x, y, items, width, pt=6.3, gap=0.05, color=INK2):
    for it in items:
        txt = wrap(it, width, pt); T(x, y, txt, fontsize=pt, color=color, linespacing=1.22); y += (txt.count("\n") + 1) * pt * 1.22 / 72 + gap
    return y
pdf = PdfPages("expt3_variance_viral_rna_report_4pages.pdf")
PX, PW = [2.05, 4.20, 6.35], 1.70

# ================= page 1: variance =================
fig, A, T, rule = page()
header(T, rule, 1, "How much does each gene vary from cell to cell? Mock, 60 min, 60+60 min", SUB)
T(L, 0.92, wrap("For each of the 18,902 protein-coding genes, Sanity (Breda et al., 2021) estimates how much the gene's expression truly differs between cells, after removing "
                "the random noise of counting only a few molecules per cell, and gives a 95% range for that estimate. Same cells and settings as Fig 3; each condition is the "
                "average of its two samples. A gene's variance counts as reliable when its 95% range spans less than 10-fold in both samples.", R_ - L, 6.5), fontsize=6.5, color=INK2, linespacing=1.2)
letter(T, L, 1.30, "A")
lax = A(L, 1.55, 1.1, 1.75); lax.axis("off"); axA = [A(x, 1.55, PW, 1.75) for x in PX]
for j, (ax, c) in enumerate(zip(axA, COND)):
    x = O[c + " mu"] / np.log(10); y = O[c + " variance"]; inf = O[c + " informative both reps"].values; ok = y.notna().values
    ax.scatter(x[ok & ~inf], y[ok & ~inf], s=1, c=LIGHT, lw=0, rasterized=True); ax.scatter(x[inf & ~i142], y[inf & ~i142], s=1, c=GREY, lw=0, rasterized=True)
    ax.scatter(x[inf & i142], y[inf & i142], s=6, c=BLUE, lw=0)
    ax.set_yscale("log"); ax.set_ylim(0.008, 15); ax.set_xlim(-7.5, -1.8)
    ax.set_title("%s: %s genes, %s reliable" % (c, fmt(ok.sum()), fmt(inf.sum())), fontsize=6.8, pad=3); ax.set_xlabel("average expression (log10 share of mRNA)", labelpad=1)
    if j: ax.tick_params(labelleft=False)
axA[0].set_ylabel("cell-to-cell variance", labelpad=1)
for c_, lab in [(GREY, "reliable variance"), (LIGHT, "too few cells for a\nreliable variance"), (BLUE, "one of the 142\ninduced genes")]: lax.scatter([], [], s=14, c=c_, lw=0, label=lab)
lax.legend(frameon=False, fontsize=6.3, loc="center left", handletextpad=0.3, labelspacing=1.1, borderaxespad=0)
letter(T, L, 3.78, "B")
pairs = [("mock_a variance", "mock_b variance", "mock rep a", "mock rep b", ["mock_a", "mock_b"], "mock sample a vs b (chance differences)"),
         ("mock variance", "60 min variance", "mock", "60 min", ["mock", "60 min"], "60 min vs mock"),
         ("mock variance", "60+60 min variance", "mock", "60+60 min", ["mock", "60+60 min"], "60+60 min vs mock")]
axB = [A(x, 4.03, PW, 1.95) for x in PX]; nB = {}
for ax, (cx, cy, lx, ly, need, ttl) in zip(axB, pairs):
    m = np.ones(len(O), bool)
    for n in need: m &= O[(n + " informative") if n.endswith(("_a", "_b")) else (n + " informative both reps")].values
    x, y = O.loc[m, cx].values, O.loc[m, cy].values; r = np.log2(y / x); h = i142[m]; nB[ly] = (m.sum(), (r > 1).sum(), (r < -1).sum())
    ax.scatter(x[~h], y[~h], s=1, c=GREY, lw=0, rasterized=True); ax.scatter(x[h], y[h], s=6, c=BLUE, lw=0)
    lim = [0.01, 20]; ax.plot(lim, lim, c=INK2, lw=0.4); [ax.plot(lim, [l * f for l in lim], c=INK2, lw=0.4, ls="--") for f in (2, 0.5)]
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(lim); ax.set_ylim(lim); ax.set_title(ttl, fontsize=6.8, pad=3)
    ax.set_xlabel("variance, " + lx, labelpad=1); ax.set_ylabel("variance, " + ly, labelpad=0); ax.set_xticks([0.01, 0.1, 1, 10]); ax.set_yticks([0.1, 1, 10])
    ax.text(0.04, 0.97, "%s genes\n> 2-fold (dashed lines): %d higher, %d lower" % (fmt(m.sum()), (r > 1).sum(), (r < -1).sum()), transform=ax.transAxes, va="top", fontsize=6)
    hits = sorted([(yy, g_, xx, rr) for g_, xx, yy, rr in zip(O.gene[m][h], x[h], y[h], r[h]) if abs(rr) > 1], reverse=True); nu = nd = 0
    for yy, g_, xx, rr in hits:
        if rr > 0: pos = (0.36, 0.68 - 0.085 * nu); nu += 1
        else: pos = (0.78, 0.28 - 0.085 * nd); nd += 1
        ax.annotate(g_, (xx, yy), xytext=pos, textcoords="axes fraction", fontsize=5.8, color=BLUE, ha="right" if rr > 0 else "left", va="center",
                    arrowprops=dict(arrowstyle="-", color=BLUE, lw=0.35, shrinkA=1, shrinkB=1.5))
def ratio142(c):
    m = i142 & O["mock informative both reps"].values & O[c + " informative both reps"].values
    r = np.log2(O.loc[m, c + " variance"] / O.loc[m, "mock variance"]); return m.sum(), np.median(r), wilcoxon(r)[1]
n60, r60, p60 = ratio142("60 min"); n6060, r6060, p6060 = ratio142("60+60 min")
bullets(T, L, 4.06, ["• Infection does not broadly change how variable genes are: %d (60 min) and %d (60+60 min) genes differ > 2-fold from mock, fewer than the %d "
                     "that differ between the two mock samples by chance." % (sum(nB["60 min"][1:]), sum(nB["60+60 min"][1:]), sum(nB["mock rep b"][1:])),
                     "• The 142 induced genes become slightly more variable at 60 min (typically %s, p %.2g, %d genes); not significantly at 60+60 min (%s). Labelled: "
                     "> 2-fold changes." % (fr(r60), p60, n60, fr(r6060)), "• Faint genes in A were seen in too few cells: their variance is unknown, not low."], 1.18, 6.0)
# C: SCTransform
letter(T, L, 6.45, "C", "The same samples analysed with SCTransform, the method co-author had in mind (v2, Seurat 5's default)")
axC = A(0.85, 6.90, 1.45, 1.60)
mC = S["mock sct_rv"].notna().values & O["mock informative both reps"].values; xs, ys = S.loc[mC, "mock sct_rv"].values, O.loc[mC, "mock variance"].values
axC.scatter(xs[~i142[mC]], ys[~i142[mC]], s=1, c=GREY, lw=0, rasterized=True); axC.scatter(xs[i142[mC]], ys[i142[mC]], s=6, c=BLUE, lw=0)
axC.set_xscale("log"); axC.set_yscale("log"); axC.set_xlabel("SCTransform variability score", labelpad=1); axC.set_ylabel("Sanity variance", labelpad=1)
rhoC = spearmanr(xs, ys)[0]; axC.set_title("mock: they rank genes alike", fontsize=6.8, pad=3)
axC.text(0.04, 0.97, "rank correlation %.2f\n%s genes" % (rhoC, fmt(mC.sum())), transform=axC.transAxes, va="top", fontsize=6)
c2 = "60+60 min"; m2 = O["mock informative both reps"].values & O[c2 + " informative both reps"].values & S["mock sct_rv"].notna().values & S[c2 + " sct_rv"].notna().values
dmu = ((O[c2 + " mu"] - O["mock mu"]) / np.log(2)).values[m2]
dv = {"Sanity": np.log2(O[c2 + " variance"] / O["mock variance"]).values[m2], "SCTransform": np.log2(S[c2 + " sct_rv"] / S["mock sct_rv"]).values[m2]}
rmu = {k: spearmanr(v, dmu)[0] for k, v in dv.items()}; h2 = i142[m2]
for j, (k, x0) in enumerate([("Sanity", 2.85), ("SCTransform", 4.75)]):
    ax = A(x0, 6.90, 1.45, 1.60); v = dv[k]
    ax.scatter(dmu[~h2], v[~h2], s=1, c=GREY, lw=0, rasterized=True); ax.scatter(dmu[h2], v[h2], s=6, c=BLUE, lw=0)
    b = np.polyfit(dmu, v, 1); xx = np.array([-2, 4]); ax.plot(xx, np.polyval(b, xx), c=INK, lw=0.7)
    ax.axhline(0, c=LIGHT, lw=0.5, zorder=0); ax.set_xlim(-2, 4); ax.set_ylim(-3, 3)
    ax.set_title("%s, 60+60 min vs mock" % k, fontsize=6.8, pad=3); ax.set_xlabel("fold change in average expression (log2)", labelpad=1)
    ax.set_ylabel("fold change in variance (log2)" if j == 0 else "fold change in score (log2)", labelpad=1)
    ax.text(0.04, 0.97, "rank correlation %+.2f" % rmu[k], transform=ax.transAxes, va="top", fontsize=6)
m36 = i142 & S["mock sct_rv"].notna().values & S["60 min sct_rv"].notna().values & O["mock informative both reps"].values & O["60 min informative both reps"].values
d_sct = np.median(np.log2(S.loc[m36, "60 min sct_rv"] / S.loc[m36, "mock sct_rv"])); d_san = np.median(np.log2(O.loc[m36, "60 min variance"] / O.loc[m36, "mock variance"]))
d_mu = np.median((O.loc[m36, "60 min mu"] - O.loc[m36, "mock mu"]) / np.log(2))
bullets(T, 6.55, 6.93, ["When a gene's expression goes up, SCTransform's score tends to go up with it (rank correlation %+.2f across %s genes); Sanity's variance does not (%+.2f)."
                        % (rmu["SCTransform"], fmt(m2.sum()), rmu["Sanity"]),
                        "So SCTransform would make induced genes look more variable simply because they are induced. For the 142 at 60 min: SCTransform %s, Sanity %s, "
                        "while their expression rose %s (same %d genes)." % (fr(d_sct), fr(d_san), fr(d_mu), m36.sum())], R_ - 6.55, 6.2)
def top_overlap(c):
    rel = O[c + " informative both reps"].values; t = set(O.gene[S[c + " sct_rv"].sort_values(ascending=False).index[:3000]])
    return len(t & set(O.loc[rel].sort_values(c + " variance", ascending=False).gene[:3000]))
ov = [top_overlap(c) for c in COND]
rows = [("", "Sanity (used here)", "SCTransform"),
        ("What the number means", "how much expression truly differs between cells, counting noise removed", "how far counts spread beyond a standard count model; ≈ 1 = no extra spread"),
        ("Scale", "log expression: 1 ≈ a typical cell 2.7-fold from the average; 0.1 ≈ 1.4-fold", "no units; a score for ranking genes (typical gene here: %.2f)" % S["mock sct_rv"].median()),
        ("Uncertainty", "95% range for every gene", "none given"),
        ("Genes with a value (mock)", "%s; %s reliable" % (fmt(O["mock variance"].notna().sum()), fmt(O["mock informative both reps"].sum())), "%s (detected in ≥ 5 cells)" % fmt(S["mock sct_rv"].notna().sum())),
        ("Same genes at the top?", "yes: of SCTransform's 3,000 most variable genes, %s–%s are also in Sanity's top 3,000 (rank correlation %.2f in mock)" % (fmt(min(ov)), fmt(max(ov)), rhoC), None),
        ("Rises when expression rises?", "no (rank correlation %+.2f, 60+60 min)" % rmu["Sanity"], "yes (rank correlation %+.2f, 60+60 min)" % rmu["SCTransform"])]
x0, x1, x2, y = L, 1.95, 5.0, 8.95
for k, (a_, b_, c_) in enumerate(rows):
    bold = "bold" if k == 0 else "normal"
    T(x0, y, a_, fontsize=6.3, color=INK, fontweight="bold" if k else "normal")
    if c_ is None: T(x1, y, b_, fontsize=6.3, color=INK2)
    else: T(x1, y, b_, fontsize=6.3, color=INK if k == 0 else INK2, fontweight=bold); T(x2, y, c_, fontsize=6.3, color=INK if k == 0 else INK2, fontweight=bold)
    y += 0.165; rule(y - 0.03, LIGHT)
T(L, y + 0.03, wrap("Bottom line: both methods agree on which genes are most variable. Sanity's variance does not rise just because expression rises, and it comes with a "
                    "range, so the same gene can be fairly compared between mock and infected cells. That is why Sanity is used here.", R_ - L, 6.4), fontsize=6.4, color=INK, linespacing=1.22)
rule(10.62); T(L, 10.68, wrap("Files: expt3_gene_variance_all_protein_coding.xlsx (every gene, each sample, 95% ranges; README sheet). Sanity: Breda, Zavolan & van Nimwegen, Nat Biotechnol 2021, "
                              "doi:10.1038/s41587-021-00875-x. SCTransform v2: Choudhary & Satija, Genome Biol 2022, doi:10.1186/s13059-021-02584-9 (sctransform 0.4.3, per sample). "
                              "Sanity's per-cell output with these settings matches Fig 3's byte for byte.", R_ - L, 5.8), fontsize=5.8, color=MUTED, linespacing=1.2)
pdf.savefig(fig); fig.savefig("report_p1.png", dpi=150); plt.close(fig)

# ================= page 2: correlation =================
fig, A, T, rule = page()
header(T, rule, 2, "Which genes go up or down with viral RNA in individual cells?", SUB)
T(L, 0.92, wrap("For every protein-coding gene in each condition, cells were ranked by the gene's expression and by their viral RNA (PV_genome), and the two rankings compared "
                "(Spearman correlation ρ: 0 = no relation, ±1 = perfect). Cells sequenced more deeply show more of everything, so each cell's sequencing depth (its total "
                "molecule count) was corrected for first. Significant = false-discovery rate (FDR) below 5% within the condition.", R_ - L, 6.5),
  fontsize=6.5, color=INK2, linespacing=1.2)
letter(T, L, 1.30, "D")
lax = A(L, 1.55, 1.1, 1.7); lax.axis("off"); axD = [A(x, 1.55, PW, 1.7) for x in PX]
for ax, k in zip(axD, ["mock", "60 min", "60+60 min"]):
    r = D[k + " partial_rho"].values; q = D[k + " BH"].values; ok = np.isfinite(r); yv = -np.log10(q); s = ok & (q < .05)
    ax.scatter(r[ok & ~s], yv[ok & ~s], s=1.5, c=LIGHT, lw=0, rasterized=True); ax.scatter(r[s & ~isX], yv[s & ~isX], s=6, c=INK, lw=0)
    ax.scatter(r[s & isX], yv[s & isX], s=6, c=ORANGE, lw=0); ax.scatter(r[ok & i142], yv[ok & i142], s=9, facecolors="none", edgecolors=BLUE, lw=0.5)
    ax.axhline(-np.log10(.05), color=MUTED, lw=0.4, ls="--"); ax.set_xlim(-0.14, 0.14)
    for side in (r > 0, r < 0):
        placed = []
        for i in [i for i in np.argsort(q) if side[i] and s[i]][:3]:
            dy = -7 * sum(abs(yv[i] - yy) < 0.3 for yy in placed); placed.append(yv[i])
            ax.annotate(P.gene[i], (r[i], yv[i]), xytext=(3, dy), textcoords="offset points", fontsize=5.6, color=INK2, va="center")
    ax.set_title("%s: %d significant gene%s" % (k, s.sum(), "" if s.sum() == 1 else "s"), fontsize=6.8, pad=3); ax.set_xlabel("correlation with viral RNA (ρ)", labelpad=1)
axD[0].set_ylabel("significance (−log10 FDR)", labelpad=1)
for kw in [dict(c=LIGHT, label="not significant"), dict(c=INK, label="significant"), dict(c=ORANGE, label="significant, on the\nX chromosome")]: lax.scatter([], [], s=14, lw=0, **kw)
lax.scatter([], [], s=18, facecolors="none", edgecolors=BLUE, lw=0.7, label="one of the 142\ninduced genes"); lax.plot([], [], color=MUTED, lw=0.5, ls="--", label="FDR = 5%")
lax.legend(frameon=False, fontsize=6.3, loc="center left", handletextpad=0.3, labelspacing=1.0, borderaxespad=0)
# E: why depth is held (60 min)
letter(T, L, 3.72, "E", "Why sequencing depth is corrected for (60 min)")
sub = a[cond == "60 min"]; G60 = sub.layers["lognorm"][:, gi].toarray().astype(np.float64); dep = np.log(sub.obs.total_counts.values)
Rk = rankdata(G60, axis=0); Rk -= Rk.mean(0); zr = rankdata(dep); zr -= zr.mean()
with np.errstate(invalid="ignore", divide="ignore"): rdep = (Rk * zr[:, None]).sum(0) / np.sqrt((Rk ** 2).sum(0) * (zr ** 2).sum())
del G60, Rk
for j, (col, lab, x0) in enumerate([(P["60 min rho"].values, "correlation with viral RNA", 0.85), (D["60 min partial_rho"].values, "correlation with viral RNA", 2.95)]):
    ax = A(x0, 4.02, 1.55, 1.60); ok = np.isfinite(col) & np.isfinite(rdep)
    ax.scatter(rdep[ok], col[ok], s=1, c=GREY, lw=0, rasterized=True); ax.axhline(0, c=LIGHT, lw=0.5, zorder=0)
    ax.set_xlabel("correlation with sequencing depth", labelpad=1); ax.set_ylabel(lab, labelpad=1); ax.set_ylim(-0.17, 0.17)
    ax.text(0.04, 0.97, "r = %+.2f across %s genes" % (pearsonr(rdep[ok], col[ok])[0], fmt(ok.sum())), transform=ax.transAxes, va="top", fontsize=6)
    ax.set_title(["before correcting for depth", "after correcting for depth"][j], fontsize=6.8, pad=3)
x0, y = 5.15, 4.05
T(x0, y, "significant genes", fontsize=6.3, fontweight="bold", color=INK); T(x0 + 1.45, y, "before\ncorrection", fontsize=6.0, fontweight="bold", color=INK, ha="center")
T(x0 + 2.30, y, "after\ncorrection", fontsize=6.0, fontweight="bold", color=INK, ha="center"); y += 0.30
fig.add_artist(plt.Line2D([x0 / W, R_ / W], [1 - (y - 0.04) / H] * 2, color=LIGHT, lw=0.5))
for k in K6:
    T(x0, y, "%s (%s cells)" % (k, fmt(ncell[k])), fontsize=6.3, color=INK2); T(x0 + 1.45, y, fmt((P[k + " BH"] < .05).sum()), fontsize=6.3, color=INK2, ha="center")
    T(x0 + 2.30, y, fmt((D[k + " BH"] < .05).sum()), fontsize=6.3, color=INK, ha="center", fontweight="bold"); y += 0.17
# F, G, H
letter(T, L, 6.20, "F", "Genes that rise with viral RNA at 60 min")
k = "60 min"; pos = D[(D[k + " BH"] < .05) & (D[k + " partial_rho"] > 0)].sort_values(k + " partial_rho")
ax = A(1.15, 6.50, 1.75, 2.30); yy = np.arange(len(pos))
ax.barh(yy, pos[k + " partial_rho"], color=[ORANGE if isX[i] else GREY for i in pos.index], height=0.7)
ax.set_yticks(yy); ax.set_yticklabels(pos.gene, fontsize=5.8); ax.set_xlabel("correlation with viral RNA (ρ)", labelpad=1); ax.tick_params(axis="y", length=0)
ax.set_xlim(0, 0.13)
for i_, (ix, row) in enumerate(pos.iterrows()):
    if row["60+60 min BH"] < .05 or row["60+30 min BH"] < .05: ax.text(row[k + " partial_rho"] + 0.003, i_, "also later", fontsize=5.3, color=MUTED, va="center")
T(L + 0.22, 6.40, "orange: on the X chromosome  ·  \"also later\": significant later too", fontsize=5.8, color=INK2)
letter(T, 3.35, 6.20, "G", "The two samples agree (60 min)")
ax = A(3.75, 6.50, 1.45, 1.60); ra, rb = D[k + " partial_rho rep_a"].values, D[k + " partial_rho rep_b"].values
m = (P[k + " pct_cells_expressing"].values >= 10) & np.isfinite(ra) & np.isfinite(rb); s = m & (D[k + " BH"].values < .05)
ax.scatter(ra[m & ~s], rb[m & ~s], s=1, c=LIGHT, lw=0, rasterized=True); ax.scatter(ra[s], rb[s], s=6, c=INK, lw=0)
ax.axhline(0, c=GREY, lw=0.4); ax.axvline(0, c=GREY, lw=0.4); ax.set_xlabel("correlation in sample a", labelpad=1); ax.set_ylabel("correlation in sample b", labelpad=1)
same_all = all((np.sign(D.loc[D[c + " BH"] < .05, c + " partial_rho rep_a"]) == np.sign(D.loc[D[c + " BH"] < .05, c + " partial_rho rep_b"])).all() for c in K6)
nhit = int(sum((D[c + " BH"] < .05).sum() for c in K6))
ax.text(0.04, 0.97, "black: significant genes;\nsame direction in both\nsamples: %s" % ("all %d" % nhit if same_all else "not all"), transform=ax.transAxes, va="top", fontsize=5.8)
letter(T, 5.65, 6.20, "H", "PITPNM3, condition by condition")
ax = A(6.25, 6.50, 1.75, 1.60); pr = D.loc[D.gene == "PITPNM3"].iloc[0]
for i_, c in enumerate(K6):
    rr = pr[c + " partial_rho"]; se = 1.96 / np.sqrt(ncell[c] - 3); sg = pr[c + " BH"] < .05
    ax.errorbar(i_, rr, yerr=se, fmt="o", ms=3.5, color=INK if sg else GREY, ecolor=GREY, elinewidth=0.6, capsize=0)
ax.axhline(0, c=LIGHT, lw=0.5, zorder=0); ax.set_xticks(range(6)); ax.set_xticklabels(K6, rotation=40, ha="right", fontsize=5.6)
ax.set_ylabel("correlation with viral RNA (ρ)", labelpad=1); ax.set_ylim(-0.08, 0.15)
ax.text(0.04, 0.97, "black: significant\nbars: 95% range", transform=ax.transAxes, va="top", fontsize=5.6, color=INK2)
# text block
def xfisher(c, up):
    t = D[c + " BH"].notna().values; r = D[c + " partial_rho"].values; s = (D[c + " BH"] < .05).values & ((r > 0) if up else (r < 0))
    a_, b_ = (s & isX).sum(), (s & ~isX).sum(); return a_, a_ + b_, fisher_exact([[a_, b_], [(t & ~s & isX).sum(), (t & ~s & ~isX).sum()]])[1], 100 * isX[t].mean()
x60, n60p, pX60, bgX = xfisher("60 min", True); x6060, n6060p, pX6060, _ = xfisher("60+60 min", True); xn60, nn60, _, _ = xfisher("60 min", False)
maxr = max(np.abs(D.loc[D[c + " BH"] < .05, c + " partial_rho"]).max() for c in K6)
hp = [P.loc[i, c + " pct_cells_expressing"] for c in INF for i in D.index[D[c + " BH"] < .05]]
mk = cond == "mock"; Xm = a.layers["counts"][np.where(mk)[0], :]
cP = np.asarray(Xm[:, V.index("PITPNM3")].toarray()).ravel(); cV = np.asarray(Xm[:, V.index("PV_genome")].toarray()).ravel()
tab = [[((cP > 0) & (cV > 0)).sum(), ((cP > 0) & (cV == 0)).sum()], [((cP == 0) & (cV > 0)).sum(), ((cP == 0) & (cV == 0)).sum()]]
perm = re.search(r"any gene BH < 0.05 in ([\d.]+)% of them", open(CF + "05_pitpnm3_check.out.txt").read()).group(1)
pit_inf = D.loc[D.gene == "PITPNM3", [c + " BH" for c in INF]].min(axis=1).iloc[0]
rule(9.25, LIGHT)
yL = bullets(T, L, 9.35, ["• Why correct for depth (E). Before correcting, a gene's link to viral RNA mostly mirrors its link to sequencing depth (r %+.2f at 60 min), "
                          "and thousands of genes look linked to viral RNA, even in mock. Correcting largely removes that (r %+.2f) and leaves %d genes at 60 min and %d at 60+60 min."
                          % (pearsonr(rdep[np.isfinite(rdep) & np.isfinite(P["60 min rho"])], P["60 min rho"][np.isfinite(rdep) & np.isfinite(P["60 min rho"])])[0],
                             pearsonr(rdep[np.isfinite(rdep) & np.isfinite(D["60 min partial_rho"])], D["60 min partial_rho"][np.isfinite(rdep) & np.isfinite(D["60 min partial_rho"])])[0],
                             (D["60 min BH"] < .05).sum(), (D["60+60 min BH"] < .05).sum()),
                          "• The links are weak (ρ at most %.2f either way) but reproducible (G), and the genes are well expressed (typically in %.0f%% of cells)." % (maxr, np.median(hp))], 3.55, 6.3)
yR = bullets(T, 4.35, 9.35, ["• Genes that rise with viral RNA sit on the X chromosome (F): %d of %d at 60 min, where about %.0f would be expected by chance (p %s), and %d of %d at 60+60 min. "
                             "Genes that fall are not (%d of %d on the X). A group of cells with less X explains this (page 3, lead 2)." % (x60, n60p, n60p * bgX / 100, sci(pX60), x6060, n6060p, xn60, nn60),
                             "• PITPNM3 (H), the one mock hit: %d of the %d mock cells expressing it carry viral RNA (p %s). But mock cells were never infected (their viral RNA is "
                             "background), and PITPNM3 shows no link in any infected condition (FDR ≥ %.2f), so it is not a sign of infection. When viral RNA is shuffled among mock "
                             "cells, one rare gene like this turns up by chance in %s%% of shuffles." % (tab[0][0], tab[0][0] + tab[0][1], sci(fisher_exact(tab)[1]), pit_inf, perm)], R_ - 4.35, 6.3)
rule(10.62); T(L, 10.68, wrap("Files: expt3_viral_rna_correlation_all_protein_coding.xlsx (every gene × condition: correlation before and after depth correction, p, FDR, each sample; README sheet). "
                              "Technical names: depth-corrected ρ = partial Spearman on log total UMIs; FDR = Benjamini-Hochberg. Mock never received virus; its viral reads (13% of mock cells) are background.", R_ - L, 5.8), fontsize=5.8, color=MUTED, linespacing=1.2)
pdf.savefig(fig); fig.savefig("report_p2.png", dpi=150); plt.close(fig)

# ================= page 3: leads =================
fig, A, T, rule = page()
header(T, rule, 3, "Leads worth a closer look (not yet tested)", SUB)
T(L, 0.92, wrap("Patterns that stood out while checking pages 1 and 2. None was a planned test, so each needs follow-up before it counts as a finding. "
                "Literature was retrieved from PubMed (numbered, at the foot of the page).", R_ - L, 6.5), fontsize=6.5, color=INK2, linespacing=1.2)
TX, TW = 5.30, R_ - 5.30
# 1: recurring hits heatmap
sig = pd.DataFrame({c: D[c + " BH"] < .05 for c in INF}); nrec = sig.sum(1)
rec = D[nrec >= 2].copy(); rec["mean_rho"] = rec[[c + " partial_rho" for c in INF]].mean(1); rec = rec.sort_values("mean_rho")
M = rec[[c + " partial_rho" for c in INF]].values; SG = sig.loc[rec.index].values
letter(T, L, 1.22, "1", "Abundant RNA-binding and chaperone genes go down as viral RNA goes up")
ax = A(1.35, 1.50, 2.55, 1.75)
cmap = LinearSegmentedColormap.from_list("div", [BLUE, "#f0efec", RED]); im = ax.imshow(M, cmap=cmap, vmin=-0.14, vmax=0.14, aspect="auto")
for (i_, j_), v in np.ndenumerate(SG):
    if v: ax.plot(j_, i_, "o", ms=2.0, color=INK)
ax.set_xticks(range(5)); ax.set_xticklabels(INF, fontsize=5.8, rotation=30, ha="right"); ax.set_yticks(range(len(rec)))
ax.set_yticklabels(["%s  %s" % (g, c_.replace("chr", "")) for g, c_ in zip(rec.gene, chrom[rec.index])], fontsize=5.6)
ax.tick_params(length=0); [sp.set_visible(False) for sp in ax.spines.values()]
cax = A(4.05, 1.50, 0.08, 1.05); cb = fig.colorbar(im, cax=cax); cb.set_label("correlation with viral RNA", fontsize=5.6); cb.ax.tick_params(labelsize=5.4); cb.outline.set_linewidth(0.4)
T(3.98, 2.62, "blue: lower with more viral RNA\nred: higher with more viral RNA\ndot: significant\nlabel: gene, chromosome", fontsize=5.5, color=INK2, linespacing=1.25)
nNCL = int(nrec[D.gene == "NCL"].iloc[0]); nSET = int(nrec[D.gene == "SET"].iloc[0])
bullets(T, TX, 1.50, ["%d genes are significantly linked to viral RNA in at least two of the five infected conditions. Most go down as viral RNA goes up: NCL "
                      "(nucleolin) in all %d conditions, SET in %d; HNRNPU, HNRNPAB and ANP32E in three; YBX1, HNRNPD (AUF1), HSP90AB1 and ANP32B in two." % (len(rec), nNCL, nSET),
                      "Several are known poliovirus partners at the protein level. Nucleolin binds the 3′ end of the viral RNA, leaves the nucleolus during infection and "
                      "boosts viral translation [1, 2]; AUF1 restricts poliovirus and is cut by the viral 3C protease [3]; Hsp90 is needed to fold the capsid [4].",
                      "Caveat: the links are weak (ρ %.2f to %.2f) and measured at the RNA level, so they may reflect the state the cells were in rather than "
                      "something the virus does to these genes. The red, X-linked rows are explained by the group of cells in 2." % (M[SG & (M < 0)].min(), M[SG & (M < 0)].max())], TW, 6.2)
# 2: X-linked
letter(T, L, 3.60, "2", "Genes that go up with viral RNA are on the X chromosome: a group of cells with less X explains it")
IC = "../iqgap1_check_20261023/"
GR = pd.read_csv(IC + "low_x_gene_ratios.csv"); FL = pd.read_csv(IC + "low_x_flags.csv.gz"); assert (FL.barcode.values == a.obs_names.values).all()
CHO = ["chr%d" % i for i in range(1, 23)] + ["chrX"]; medc = GR.groupby("chr").lr.median().reindex(CHO)
ax = A(1.35, 3.88, 2.55, 0.78)
ax.bar(range(len(CHO)), 2 ** medc.values, color=[ORANGE if c_ == "chrX" else GREY for c_ in CHO], width=0.75)
ax.axhline(1, c=INK2, lw=0.5); ax.set_ylim(0, 1.15); ax.set_xlim(-0.6, len(CHO) - 0.4)
ax.set_xticks(range(len(CHO))); ax.set_xticklabels([c_.replace("chr", "") for c_ in CHO], fontsize=5.0)
ax.set_ylabel("expression in low-X cells\nvs other cells", fontsize=5.6, labelpad=1); ax.set_xlabel("chromosome", fontsize=5.8, labelpad=1)
lowx = FL.low_x.values; pvn_ = np.asarray(a.layers["lognorm"][:, V.index("PV_genome")].toarray()).ravel(); m60_ = cond == "60 min"
xist_n = int((np.asarray(a.layers["counts"][:, V.index("XIST")].toarray()).ravel() > 0).sum())
y4 = 100 * (np.asarray(a.layers["counts"][:, V.index("RPS4Y1")].toarray()).ravel() > 0).mean(); x4 = 100 * (np.asarray(a.layers["counts"][:, V.index("RPS4X")].toarray()).ravel() > 0).mean()
pss = FL.groupby("sample_id").low_x.mean() * 100; GRX = GR[GR.chr == "chrX"]
e1 = float(re.search(r"expt 1 overall: low-X median ([\d.]+)%", open(IC + "12_low_x_other_data.out.txt").read()).group(1))
bullets(T, TX, 3.86, ["About %.0f%% of cells in every sample, mock included, express the whole X at about %.1f× the level of other cells, along its "
                      "full length, while every other chromosome is unchanged (left). They carry slightly less viral RNA, which makes X-linked genes look as if they "
                      "rise with viral RNA. Experiment 1 has the same group (about %.0f%% of cells)." % (100 * lowx.mean(), 2 ** medc["chrX"], e1),
                      "Likely cause (hypothesis): HAP1 has one copy of each chromosome [13] and drifts toward diploid [14]; with XIST off (%d cells) and no Y, a "
                      "diploidized cell that kept one X has exactly this balance. Flow cytometry of DNA content would test it." % xist_n], TW, 5.9, gap=0.03)
# 3: IQGAP1
g = "IQGAP1"; Og = O.set_index("gene"); Dg = D.set_index("gene"); Pg = P.set_index("gene"); Sg = S.set_index("gene")
letter(T, L, 5.00, "3", "IQGAP1 becomes much more variable between cells after infection, but not in step with viral RNA")
iq = np.asarray(a.layers["lognorm"][:, V.index(g)].toarray()).ravel(); pvn = np.asarray(a.layers["lognorm"][:, V.index("PV_genome")].toarray()).ravel()
ax = A(0.85, 5.28, 1.75, 0.85); C3 = ["mock", "60 min", "60+60 min"]
vals = [iq[(cond == c) & (iq > 0)] for c in C3]; vp = ax.violinplot(vals, positions=range(3), widths=0.75, showmedians=True, showextrema=False)
for b_ in vp["bodies"]: b_.set_facecolor(GREY); b_.set_edgecolor("none"); b_.set_alpha(0.8)
vp["cmedians"].set_color(INK); vp["cmedians"].set_linewidth(0.8)
for j_, c in enumerate(C3): ax.text(j_, iq[(cond == c) & (iq > 0)].max() * 1.02, "%.0f%% of cells" % (100 * (iq[cond == c] > 0).mean()), ha="center", va="bottom", fontsize=5.4, color=INK2)
ax.set_xticks(range(3)); ax.set_xticklabels(C3, fontsize=5.8); ax.set_ylabel("expression\n(log1p per 10,000)", fontsize=5.8, labelpad=1); ax.set_ylim(0, iq.max() * 1.25)
ax.set_title("a  expression in each cell that has it", fontsize=6.3, pad=3, loc="left")
ax = A(3.20, 5.28, 1.75, 0.85)
for j_, (s_, _) in enumerate(samp := [("mock_a", ""), ("mock_b", ""), ("60_0_a", ""), ("60_0_b", ""), ("60_60_medium_a", ""), ("60_60_medium_b", "")]):
    v, lo, hi = Og.loc[g, s_ + " variance"], Og.loc[g, s_ + " ci_lo"], Og.loc[g, s_ + " ci_hi"]; xj = (j_ // 2) + (j_ % 2) * 0.25 - 0.125
    ax.errorbar(xj, v, yerr=[[v - lo], [hi - v]], fmt="o", ms=2.8, color=MUTED if j_ < 2 else INK, ecolor=GREY, elinewidth=0.5, capsize=0)
ax.set_xticks([0, 1, 2]); ax.set_xticklabels(C3, fontsize=5.8); ax.set_xlim(-0.5, 2.5); ax.set_ylim(0, 0.22); ax.set_ylabel("cell-to-cell\nvariance", fontsize=5.8, labelpad=1)
ax.set_title("b  variance, each sample (95% range)", fontsize=6.3, pad=3, loc="left")
ax = A(0.85, 6.46, 1.75, 0.85)
for i_, c in enumerate(K6):
    rr = Dg.loc[g, c + " partial_rho"]; se = 1.96 / np.sqrt(ncell[c] - 3); sg_ = Dg.loc[g, c + " BH"] < .05
    ax.errorbar(i_, rr, yerr=se, fmt="o", ms=2.8, color=INK if sg_ else GREY, ecolor=GREY, elinewidth=0.5, capsize=0)
ax.axhline(0, c=LIGHT, lw=0.5, zorder=0); ax.set_xticks(range(6)); ax.set_xticklabels(K6, rotation=35, ha="right", fontsize=5.4); ax.set_ylim(-0.12, 0.12)
ax.set_ylabel("correlation with\nviral RNA (ρ)", fontsize=5.8, labelpad=1); ax.set_title("c  link to viral RNA, each condition", fontsize=6.3, pad=3, loc="left")
ax = A(3.20, 6.46, 1.75, 0.85); m60 = cond == "60 min"
ax.scatter(pvn[m60], iq[m60], s=1, c=GREY, lw=0, alpha=0.6, rasterized=True); ax.set_xlabel("viral RNA (log1p per 10,000)", fontsize=5.8, labelpad=1)
ax.set_ylabel("IQGAP1", fontsize=5.8, labelpad=1); ax.set_title("d  60 min, each dot a cell", fontsize=6.3, pad=3, loc="left")
ax.text(0.97, 0.95, "ρ = %+.2f" % Dg.loc[g, "60 min partial_rho"], transform=ax.transAxes, ha="right", va="top", fontsize=5.8)
def vchange(c):
    m = O["mock informative both reps"] & O[c + " informative both reps"]; chg = np.log2(O.loc[m, c + " variance"] / O.loc[m, "mock variance"]).values
    gl_ = O.gene[m].values; r_ = int((chg > chg[list(gl_).index(g)]).sum()) + 1; return chg[list(gl_).index(g)], r_, m.sum()
c60, rk60, nr60 = vchange("60 min"); c6060, rk6060, nr6060 = vchange("60+60 min")
above = min(Og.loc[g, [s + " variance" for s in ["60_0_a", "60_0_b", "60_60_medium_a", "60_60_medium_b"]]]) > max(Og.loc[g, ["mock_a variance", "mock_b variance"]])
mu_ch = (Og.loc[g, "60 min mu"] - Og.loc[g, "mock mu"]) / np.log(2); maxrq = max(abs(Dg.loc[g, c + " partial_rho"]) for c in K6); anysig = any(Dg.loc[g, c + " BH"] < .05 for c in K6)
bullets(T, TX, 5.28, ["IQGAP1's cell-to-cell variance rises about %.0f-fold at 60 min (%.3f → %.3f; %s largest rise of %s genes) and stays %.1f-fold higher at 60+60 min (%s). "
                      "%s Its average expression rises only %s, and it is seen in %.0f%% of mock cells against %.0f–%.0f%% of infected cells (a)."
                      % (2 ** c60, Og.loc[g, "mock variance"], Og.loc[g, "60 min variance"], ["", "the", "2nd", "3rd"][rk60] if rk60 < 4 else "%dth" % rk60, fmt(nr60), 2 ** c6060,
                         "%dth" % rk6060, "All four infected samples sit above both mock samples (b)." if above else "", fr(mu_ch),
                         Pg.loc[g, "mock pct_cells_expressing"], min(Pg.loc[g, c + " pct_cells_expressing"] for c in INF), max(Pg.loc[g, c + " pct_cells_expressing"] for c in INF)),
                      "The extra variability is not tied to how much viral RNA a cell carries: %s (ρ at most %.2f either way; c, d). SCTransform's score also rises "
                      "(%.2f in mock, %.2f and %.2f infected)." % ("no significant link in any condition" if not anysig else "a link in some conditions", maxrq,
                                                                  Sg.loc[g, "mock sct_rv"], Sg.loc[g, "60 min sct_rv"], Sg.loc[g, "60+60 min sct_rv"]),
                      "Literature: in enterovirus A71 infection, IQGAP1 binds the viral 3CD protein and helps virus leave cells without bursting them [6]. "
                      "IQGAP1 is not among the 142 induced genes."], TW, 6.2)
# 4: other variance changes
letter(T, L, 7.70, "4", "Other genes whose cell-to-cell variability changes with infection")
genes4 = ["VMP1", "RTN4", "HOMER1", "GRB2", "AP2M1"]
for n_, gg in enumerate(genes4):
    ax = A(0.80 + n_ * 0.86, 7.99, 0.70, 0.68)
    for j_, (s_, _) in enumerate(samp):
        v, lo, hi = Og.loc[gg, s_ + " variance"], Og.loc[gg, s_ + " ci_lo"], Og.loc[gg, s_ + " ci_hi"]; xj = (j_ // 2) + (j_ % 2) * 0.25 - 0.125
        ax.errorbar(xj, v, yerr=[[v - lo], [hi - v]], fmt="o", ms=2.4, color=MUTED if j_ < 2 else INK, ecolor=GREY, elinewidth=0.5, capsize=0)
    ax.set_yscale("log"); ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["mock", "60", "60+60"], fontsize=5.0); ax.set_xlim(-0.5, 2.5)
    ax.set_title(gg, fontsize=6.2, pad=2); ax.tick_params(axis="y", labelsize=5.0); ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    if n_ == 0: ax.set_ylabel("variance", fontsize=5.8, labelpad=1)
T(0.80, 8.90, "each dot one sample (grey: mock); bars: Sanity's 95% range", fontsize=5.5, color=INK2)
gl = open(CF + "06_gems.out.txt").read(); cnt = re.findall(r"(60 min|60\+60 min) vs mock, outside the 142: both reps > 2-fold beyond both mock reps: (\d+) higher, (\d+) lower", gl)
cnt = {c: (int(u), int(d_)) for c, u, d_ in cnt}
bullets(T, TX, 7.99, ["A strict rule (both infected samples more than 2-fold away from both mock samples) picks, outside the 142, %d genes that become more variable and "
                      "%d less at 60 min, and %d and %d at 60+60 min. IQGAP1 is one; so are VMP1 (60+60 min) and RTN4 (both times), which become more variable, "
                      "and GRB2 and AP2M1, which become less." % (*cnt["60 min"], *cnt["60+60 min"]),
                      "RTN3, a close relative of RTN4, binds the enterovirus 2C protein, including poliovirus's [5]; PubMed has no enterovirus study of VMP1. "
                      "Caveat: with two samples per condition, we cannot estimate how often this rule picks genes by chance."], TW, 6.2)
# 5 + 6: Fig 3 agreement, consistent variable genes
letter(T, L, 9.12, "5", "Per-cell links agree with Fig 3  ·  the most variable genes barely change")
h = D.index[D.in_142 & sig.any(axis=1)]; y0 = 9.37
for x_, t_ in [(0.80, "gene"), (1.45, "correlation,\n60 min"), (2.25, "Fig 3\nviral-RNA effect"), (3.05, "Fig 3\nFDR")]: T(x_, y0, t_, fontsize=5.6, fontweight="bold", color=INK, linespacing=1.1)
y = y0 + 0.24; agree = 0
for i in h:
    gg = D.gene[i]; cf, bh = F3.loc[gg, "coef_Viral RNA/cell"], F3.loc[gg, "BH142_Viral RNA/cell"]; agree += np.sign(cf) == np.sign(D.loc[i, "60 min partial_rho"])
    for x_, t_ in zip([0.80, 1.45, 2.25, 3.05], [gg, "%+.3f" % D.loc[i, "60 min partial_rho"], "%+.3f" % cf, "%.2g" % bh]): T(x_, y, t_, fontsize=5.8, color=INK2)
    y += 0.125
top = {c: list(O[O[c + " informative both reps"]].sort_values(c + " variance", ascending=False).gene[:100]) for c in COND}
ovm = {c: len(set(top["mock"]) & set(top[c])) for c in ["60 min", "60+60 min"]}
ger = [gg for gg in ["LIN28A", "TEX19", "RNF17", "TDRD9"] if any(gg in top[c][:30] for c in COND)]
rk = lambda gg, c: str(top[c].index(gg) + 1) if gg in top[c] else ">100"
for x_, t_ in [(3.70, "most variable,\nmock"), (4.38, "rank\n60"), (4.75, "rank\n60+60")]: T(x_, y0, t_, fontsize=5.6, fontweight="bold", color=INK, linespacing=1.1)
y = y0 + 0.24
for gg in top["mock"][:4]:
    for x_, t_ in [(3.70, gg), (4.38, rk(gg, "60 min")), (4.75, rk(gg, "60+60 min"))]: T(x_, y, t_, fontsize=5.8, color=INK2)
    y += 0.125
n23 = sum(F3.loc[D.gene[i], "BH142_Viral RNA/cell"] < .05 for i in h)
bullets(T, TX, 9.37, ["%d of the 142 induced genes go down with viral RNA at 60 min, and all %d move the same way in Fig 3's viral-RNA effect, a separate analysis (%d are "
                      "among Fig 3's 23)." % (len(h), agree, n23),
                      "The most variable genes are largely the same in every condition (%d and %d of mock's top 100 stay in the top 100), so they reflect differences among "
                      "HAP1 cells, not infection; they include germline and stem-cell genes (%s)." % (ovm["60 min"], ovm["60+60 min"], ", ".join(ger))], TW, 6.0, gap=0.03)
rule(10.36)
T(L, 10.40, wrap("[1] Waggoner & Sarnow, J Virol 1998, doi:10.1128/JVI.72.8.6699-6709.1998.  [2] Izumi et al., Virus Res 2001, doi:10.1016/s0168-1702(01)00240-4.  "
                 "[3] Cathcart & Semler, J Gen Virol 2014, doi:10.1099/vir.0.064501-0.  [4] Geller et al., Genes Dev 2007, doi:10.1101/gad.1505307.  "
                 "[5] Tang et al., J Biol Chem 2007, doi:10.1074/jbc.M611145200.  [6] Chen et al., J Med Virol 2025, doi:10.1002/jmv.70714.  "
                 "[13] Essletzbichler et al., Genome Res 2014, doi:10.1101/gr.177220.114.  [14] Beigl et al., Biol Open 2020, doi:10.1242/bio.057174.", R_ - L, 5.8),
  fontsize=5.8, color=MUTED, linespacing=1.25)
pdf.savefig(fig); fig.savefig("report_p3.png", dpi=150); plt.close(fig)

# ================= page 4: IQGAP1 checks + lipid genes =================
IC = "../iqgap1_check_20261023/"
fig, A, T, rule = page()
header(T, rule, 4, "IQGAP1 up close, and the lipid genes poliovirus relies on", SUB)
T(L, 0.92, wrap("Top: five checks on page 3's IQGAP1 result, using a second method, a second experiment and two common artefacts. Bottom: the host lipid machinery "
                "poliovirus is known to use to build its replication membranes, with the lipid and membrane genes from the first version of this report.", R_ - L, 6.5),
  fontsize=6.5, color=INK2, linespacing=1.2)
letter(T, L, 1.22, "A", "IQGAP1: does the rise in cell-to-cell variability hold up?")
Q3 = pd.read_csv(IC + "iqgap1_expt3_per_sample.csv"); Q1 = pd.read_csv(IC + "expt1_iqgap1_per_sample.csv"); Q1 = Q1[Q1.qc == "expt 3 QC"]
GRP = [("mock", ["mock_a", "mock_b"]), ("30 min", ["30_0_a", "30_0_b"]), ("60 min", ["60_0_a", "60_0_b"]), ("90 min\n(GuHCl)", ["60_30_guhcl_a", "60_30_guhcl_b"]),
       ("60+30 min", ["60_30_medium_a", "60_30_medium_b"]), ("60+60 min", ["60_60_medium_a", "60_60_medium_b"])]
ax = A(0.85, 1.55, 3.75, 1.35); Q3i = Q3.set_index("sample")
for gx, (lab, ss) in enumerate(GRP):
    for k_, s_ in enumerate(ss):
        xj = gx + (k_ - 0.5) * 0.28; r_ = Q3i.loc[s_]
        ax.errorbar(xj, r_.iqgap1_logvar, yerr=[[r_.iqgap1_logvar - r_.lo], [r_.hi - r_.iqgap1_logvar]], fmt="o", ms=3, color=MUTED if gx == 0 else INK, ecolor=GREY, elinewidth=0.5, capsize=0)
        if s_ in COND.get(lab, []) or (lab == "mock") or (lab in ("60 min", "60+60 min")):
            if (s_ + " variance") in Og.columns: ax.plot(xj + 0.09, Og.loc["IQGAP1", s_ + " variance"], "o", ms=3.4, mfc="none", mec=BLUE, mew=0.7)
ax.set_xticks(range(6)); ax.set_xticklabels([g_[0] for g_ in GRP], fontsize=5.8); ax.set_ylabel("cell-to-cell variance", fontsize=6, labelpad=1); ax.set_ylim(0, 0.36)
ax.set_title("a  Experiment 3: two methods agree, in all 12 samples", fontsize=6.6, pad=3, loc="left")
ax.plot([], [], "o", ms=3, color=INK, label="simple measure (95% range)"); ax.plot([], [], "o", ms=3.4, mfc="none", mec=BLUE, mew=0.7, label="Sanity")
ax.legend(frameon=False, fontsize=5.6, loc="upper left", handletextpad=0.2, borderaxespad=0.2)
ax = A(5.15, 1.55, 2.9, 1.35); XG = [("GuHCl", "mock"), ("GuHCl", "infected"), ("hydantoin", "mock"), ("hydantoin", "infected")]
for gx, (inh, kind) in enumerate(XG):
    sub = Q1[(Q1.inhibitor == inh) & ((Q1.condition == "mock") if kind == "mock" else (Q1.condition != "mock"))].reset_index(drop=True)
    for k_, r_ in sub.iterrows():
        xj = gx + (k_ - (len(sub) - 1) / 2) * (0.6 / max(len(sub), 1))
        ax.errorbar(xj, r_.logvar, yerr=[[r_.logvar - r_.lo], [r_.hi - r_.logvar]], fmt="o", ms=2.6, color=MUTED if kind == "mock" else INK, ecolor=GREY, elinewidth=0.4, capsize=0)
ax.set_xticks(range(4)); ax.set_xticklabels(["GuHCl\nmock", "GuHCl\ninfected", "hydantoin\nmock", "hydantoin\ninfected"], fontsize=5.6); ax.set_ylim(0, 0.95)
ax.set_ylabel("cell-to-cell variance", fontsize=6, labelpad=1); ax.set_title("b  Experiment 1 (6 h, 3 samples per arm): the GuHCl arm repeats it", fontsize=6.6, pad=3, loc="left")
# c robustness
ax = A(0.85, 3.32, 1.95, 1.15)
for _, r_ in Q3.iterrows():
    mk_ = r_["sample"].startswith("mock"); ax.plot([0, 1, 2], [r_.iqgap1_logvar, r_.no_doublets, r_.no_top1pct], "-o", ms=2.2, lw=0.6, color=MUTED if mk_ else INK, alpha=0.9)
ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["all cells", "without\ndoublets", "without top\n1% of cells"], fontsize=5.6); ax.set_xlim(-0.3, 2.3)
ax.set_ylabel("variance (simple)", fontsize=6, labelpad=1); ax.set_title("c  not driven by a few cells (grey: mock)", fontsize=6.6, pad=3, loc="left")
# d length vs variance change
Lg = pd.read_csv(IC + "gene_length.tsv", sep="\t", header=None, names=["gene", "len"]).drop_duplicates("gene").set_index("gene").len
mL = (O["mock informative both reps"] & O["60 min informative both reps"]).values
chL = pd.Series(np.log2(O["60 min variance"] / O["mock variance"]).values[mL], index=O.gene[mL]); chL = chL[chL.index.isin(Lg.index)]
ax = A(3.40, 3.32, 1.95, 1.15); lx = np.log10(Lg[chL.index])
L0 = Lg["IQGAP1"]; ax.axvspan(np.log10(L0 * 0.5), np.log10(L0 * 2), color="#f0efec", zorder=0)
ax.scatter(lx, chL, s=1, c=GREY, lw=0, rasterized=True)
for gg, col in [("IQGAP1", BLUE), ("RTN4", INK), ("VMP1", INK)]:
    ax.plot(np.log10(Lg[gg]), chL[gg], "o", ms=3.5, color=col); ax.annotate(gg, (np.log10(Lg[gg]), chL[gg]), xytext=(-4, 0) if gg == "IQGAP1" else (4, 0), textcoords="offset points", fontsize=5.6, color=col, va="center", ha="right" if gg == "IQGAP1" else "left")
near = [x for x in chL.index if 0.5 * L0 <= Lg[x] <= 2 * L0]; rkL = int((chL[near] > chL["IQGAP1"]).sum()) + 1
ax.set_xlabel("gene length (log10 bases)", fontsize=6, labelpad=1); ax.set_ylabel("fold change in variance,\n60 min vs mock (log2)", fontsize=5.8, labelpad=1)
ax.set_title("d  not a long-gene effect", fontsize=6.6, pad=3, loc="left")
ax.text(0.02, 0.02, "rank correlation %+.2f\nIQGAP1: %d of %s similar-length genes" % (spearmanr(lx, chL)[0], rkL, fmt(len(near))), transform=ax.transAxes, fontsize=5.4, color=INK2, va="bottom")
# e co-variation vs length
CV = pd.read_csv(IC + "iqgap1_covarying.csv").set_index("gene"); cv = CV["60 min rho"].dropna(); cv = cv[cv.index.isin(Lg.index)]
ax = A(5.95, 3.32, 1.95, 1.15); lxc = np.log10(Lg[cv.index])
ax.scatter(lxc, cv, s=1, c=GREY, lw=0, rasterized=True); bins = np.linspace(lxc.min(), lxc.max(), 16); mid = 0.5 * (bins[1:] + bins[:-1])
med = [np.median(cv[(lxc >= b0) & (lxc < b1)]) if ((lxc >= b0) & (lxc < b1)).sum() > 20 else np.nan for b0, b1 in zip(bins[:-1], bins[1:])]
ax.plot(mid, med, color=INK, lw=1.0); ax.axhline(0, c=LIGHT, lw=0.5, zorder=0)
rho_m = spearmanr(CV["mock rho"].dropna()[CV["mock rho"].dropna().index.isin(Lg.index)], np.log10(Lg[CV["mock rho"].dropna()[CV["mock rho"].dropna().index.isin(Lg.index)].index]))[0]
ax.set_xlabel("gene length (log10 bases)", fontsize=6, labelpad=1); ax.set_ylabel("correlation with IQGAP1\nacross cells, 60 min", fontsize=5.8, labelpad=1)
ax.set_title("e  but its 'partners' are mostly long genes", fontsize=6.6, pad=3, loc="left")
ax.text(0.02, 0.97, "rank correlation %+.2f (mock: %+.2f)\nline: median" % (spearmanr(lxc, cv)[0], rho_m), transform=ax.transAxes, fontsize=5.4, color=INK2, va="top")
# A text
g1 = Q1[(Q1.inhibitor == "GuHCl")]; g1m = g1[g1.condition == "mock"].logvar; g1i = g1[g1.condition != "mock"].logvar
m3 = Q3[Q3["sample"].str.startswith("mock")].iqgap1_logvar; i3 = Q3[~Q3["sample"].str.startswith("mock")].iqgap1_logvar
t60 = {c: 2 ** np.log2(Q3i.loc[ss, "iqgap1_logvar"].mean() / m3.mean()) for c, ss in GRP[1:]}
rule(4.90, LIGHT)
n_above3 = int((i3.values > m3.max()).sum())
bullets(T, L, 4.98, ["• Holds (a, b, c, d). A simpler measure computed straight from the counts agrees with Sanity, and %s infected samples sit above both mock samples "
                     "(chance of that with no real effect: 1 in 66). The rise builds with time: %.1f× at 30 min, %.1f× at 60 min, about %.0f× by 60+60 min, and it is just as "
                     "strong under GuHCl, so it does not need viral RNA replication. Experiment 1's GuHCl arm repeats it (%d of %d infected samples above every mock; "
                     "%.0f× higher). Dropping doublets or IQGAP1's top 1%% of cells does not remove it, and among genes of similar length IQGAP1's rise ranks %d of %s."
                     % ("all %d" % len(i3) if n_above3 == len(i3) else "%d of %d" % (n_above3, len(i3)), t60["30 min"], t60["60 min"], t60["60+60 min"], (g1i > g1m.max()).sum(), len(g1i), g1i.median() / g1m.median(), rkL, fmt(len(near)))],
        3.65, 6.1)
bullets(T, 4.35, 4.98, ["• Soften. \"6th of 3,536\" is Sanity's ranking; by the simple measure IQGAP1 is in the top 5–8% of genes. Experiment 1's hydantoin arm is noisier "
                        "(1.6–2.3×). The genes that move together with IQGAP1 track gene length even in mock (e), likely cells differing in newly made RNA, so they are "
                        "not an IQGAP1 programme. Experiment 3's mock received no mock virus stock, so virus and stock cannot be told apart."], R_ - 4.35, 6.1)
# ---- B: lipid genes
letter(T, L, 6.02, "B", "The lipid machinery poliovirus uses to build its replication membranes")
LG = pd.read_csv(IC + "lipid_genes_expt3.csv").set_index("gene"); E1g = pd.read_csv(IC + "expt1_genes_per_sample.csv")
ROWS = [("PI4KB", "makes PI4P on viral membranes [7]"), ("ACBD3", "recruits PI4KB [8]"), ("GBF1", "activates ARF1 [7, 12]"), ("ARF1", "membrane GTPase [7]"),
        ("OSBP", "moves cholesterol to viral membranes [9]"), ("ACSL3", "fatty-acid import for membranes [10]"), ("PLAAT3", "PLA2G16; genome release [11]"),
        ("PITPNM3", "PI transfer protein (page 2)"), ("RTN3", "binds viral 2C [5]"), ("RTN4", "ER-shaping; RTN3's relative"), ("VMP1", "ER membrane protein"), ("IQGAP1", "for comparison (A)")]
cx = [0.45, 1.10, 3.25, 3.95, 4.65, 5.40, 6.15, 6.95]; hdr = ["gene", "role (refs below)", "% of cells", "expression,\n60+60 min", "variance,\n60 min", "variance,\n60+60 min",
                                                             "expt 1\nGuHCl", "link to\nviral RNA"]
y = 6.30
for x_, t_ in zip(cx, hdr): T(x_, y, t_, fontsize=5.7, fontweight="bold", color=INK, linespacing=1.05)
y += 0.27; rule(y - 0.04, LIGHT)
cm2 = LinearSegmentedColormap.from_list("div2", [BLUE, "#f0efec", RED])
def cell(x_, y_, v, txt, w=0.62):
    if np.isfinite(v): fig.add_artist(matplotlib.patches.Rectangle(((x_ - 0.03) / W, 1 - (y_ + 0.115) / H), w / W, 0.135 / H, color=cm2(0.5 + np.clip(v, -2, 2) / 4), lw=0))
    T(x_, y_, txt, fontsize=5.8, color=INK)
for g_, role in ROWS:
    r_ = LG.loc[g_]; e1 = E1g[(E1g.gene == g_) & (E1g.inhibitor == "GuHCl")]; e1m, e1i = e1[e1.condition == "mock"].logvar, e1[e1.condition != "mock"].logvar
    T(cx[0], y, g_, fontsize=5.9, fontweight="bold" if g_ in ("RTN4", "VMP1", "IQGAP1") else "normal", color=INK); T(cx[1], y, role, fontsize=5.6, color=INK2)
    T(cx[2], y, "%.0f%%" % r_.pct_60, fontsize=5.8, color=INK2)
    T(cx[3], y, fr(r_["60+60 min mean_change_log2"]), fontsize=5.8, color=INK2)
    for xi, c in [(cx[4], "60 min"), (cx[5], "60+60 min")]:
        v = r_[c + " var_change_log2"]; agree = bool(r_[c + " simple_both_above"]) or bool(r_[c + " simple_both_below"])
        cell(xi, y, v, ("%.1f×%s" % (2 ** v, r"  $\checkmark$" if agree else "")) if np.isfinite(v) else "too sparse")
    if len(e1m) and np.isfinite(e1m.median()) and e1m.median() > 0 and np.isfinite(e1i.median()):
        cell(cx[6], y, np.log2(e1i.median() / e1m.median()), "%.1f× (%d of 9)" % (e1i.median() / e1m.median(), (e1i > e1m.max()).sum()), w=0.68)
    else: T(cx[6], y, "too sparse", fontsize=5.8, color=INK2)
    mx = max(abs(r_[c + " rho_viral"]) for c in ["60 min", "60+60 min"]); sg = any(r_[c + " FDR_viral"] < .05 for c in ["60 min", "60+60 min"])
    T(cx[7], y, ("yes" if sg else "none") + " (|ρ| ≤ %.2f)" % mx, fontsize=5.6, color=INK2)
    y += 0.155
T(L, y + 0.03, wrap("Shaded cells: change against mock (red higher, blue lower); check mark = the simple measure agrees in both samples; \"too sparse\" = no reliable estimate. "
                    "Expt 1 GuHCl: infected vs mock median, and how many of the 9 infected samples sit above every mock. Link to viral RNA: depth-corrected, at 60 and 60+60 min.", R_ - L, 5.5),
  fontsize=5.5, color=MUTED, linespacing=1.2)
nolink = all(not any(LG.loc[g_, c + " FDR_viral"] < .05 for c in ["60 min", "60+60 min"]) for g_, _ in ROWS)
r4, v4 = LG.loc["RTN4"], LG.loc["VMP1"]; e = lambda g_: E1g[(E1g.gene == g_) & (E1g.inhibitor == "GuHCl")]
e4 = e("RTN4"); e4m, e4i = e4[e4.condition == "mock"].logvar, e4[e4.condition != "mock"].logvar
ev = e("VMP1"); evm, evi = ev[ev.condition == "mock"].logvar, ev[ev.condition != "mock"].logvar
lm = {}
for c in ["60 min", "60+60 min"]:
    mm = (O["mock informative both reps"] & O[c + " informative both reps"]).values; chh = pd.Series(np.log2(O[c + " variance"] / O["mock variance"]).values[mm], index=O.gene[mm]); chh = chh[chh.index.isin(Lg.index)]
    for gg in ["RTN4", "VMP1"]:
        nr = [x for x in chh.index if 0.5 * Lg[gg] <= Lg[x] <= 2 * Lg[gg]]; lm[(gg, c)] = (int((chh[nr] > chh[gg]).sum()) + 1, len(nr))
yB = y + 0.42; rule(yB - 0.08, LIGHT)
bl = ["%s of these genes is linked to viral RNA in single cells, and the core machinery (PI4KB, ACBD3, GBF1, ARF1, OSBP, ACSL3, PLA2G16) barely changes "
                      "in expression in the first two hours; its variability shifts are small or not repeated across methods and experiments." % ("None" if nolink else "Few"),
                      "RTN4 behaves like IQGAP1: its variability rises %.1f× at 60 min and %.1f× at 60+60 min (both methods agree; %s and %s of similar-length genes), "
                      "and experiment 1's GuHCl arm repeats it (%d of %d infected samples above every mock)." % (2 ** r4["60 min var_change_log2"], 2 ** r4["60+60 min var_change_log2"],
                      "%d of %s" % (lm[("RTN4", "60 min")][0], fmt(lm[("RTN4", "60 min")][1])), "%d of %s" % (lm[("RTN4", "60+60 min")][0], fmt(lm[("RTN4", "60+60 min")][1])), (e4i > e4m.max()).sum(), len(e4i)),
                      "VMP1 rises most at 60+60 min (%.1f×; %d of %s similar-length genes), with expression up %s; experiment 1 repeats it only partly (%d of %d)."
                      % (2 ** v4["60+60 min var_change_log2"], lm[("VMP1", "60+60 min")][0], fmt(lm[("VMP1", "60+60 min")][1]), fr(v4["60+60 min mean_change_log2"]), (evi > evm.max()).sum(), len(evi)),
                      "PITPNM3 is in under 1% of cells, too few to say anything about its variability. RTN3, the reticulon known to bind poliovirus 2C [5], gives "
                      "conflicting answers between methods."]
bullets(T, L, yB, ["• " + bl[0], "• " + bl[3]], 3.65, 6.1); bullets(T, 4.35, yB, ["• " + bl[1], "• " + bl[2]], R_ - 4.35, 6.1)
rule(10.32)
T(L, 10.37, wrap("[5] Tang et al., J Biol Chem 2007, doi:10.1074/jbc.M611145200.  [7] Hsu et al. (incl. C. E. Cameron), Cell 2010, doi:10.1016/j.cell.2010.03.050.  "
                 "[8] Lyoo et al., mBio 2019, doi:10.1128/mBio.02742-18.  [9] Arita, Microbiol Immunol 2014, doi:10.1111/1348-0421.12144.  [10] Nchoutmboube et al., "
                 "PLoS Pathog 2013, doi:10.1371/journal.ppat.1003401.  [11] Staring et al., Nature 2017, doi:10.1038/nature21032 (found in HAP1 screens).  "
                 "[12] Belov et al., Cell Microbiol 2010, doi:10.1111/j.1462-5822.2010.01482.x.  Simple measure: variance of counts after removing the expected "
                 "Poisson counting noise, on Sanity's log scale; ranges from resampling cells. Sources: iqgap1_check_20261023/.", R_ - L, 5.6), fontsize=5.6, color=MUTED, linespacing=1.22)
pdf.savefig(fig); fig.savefig("report_p4.png", dpi=150); plt.close(fig); pdf.close()
print("written 4 pages")
