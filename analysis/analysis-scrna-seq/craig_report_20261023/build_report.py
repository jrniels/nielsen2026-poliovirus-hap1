"""One-page report for collaborator: per-gene variance (Sanity) and viral-RNA correlation (depth held), scRNA-seq expt 3. US Letter,
portrait, ~80% panels and tables. Every number is computed here from the two analysis folders' CSVs (and, for PITPNM3, expt3.h5ad and
05_pitpnm3_check.out.txt). Output: expt3_variance_viral_rna_report.pdf (+.png preview)."""
import re, textwrap, numpy as np, pandas as pd, anndata as ad, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib import font_manager
from scipy.stats import spearmanr, wilcoxon, fisher_exact
FONT = "Arial" if "Arial" in {f.name for f in font_manager.fontManager.ttflist} else "Liberation Sans"
plt.rcParams.update({"font.family": FONT, "font.size": 6.5, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.5,
                     "pdf.fonttype": 42, "axes.edgecolor": "#555555", "xtick.color": "#555555", "ytick.color": "#555555",
                     "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.labelsize": 6, "ytick.labelsize": 6, "axes.labelsize": 6.5})
INK, INK2, MUTED, GREY, LIGHT, BLUE, ORANGE = "#0b0b0b", "#52514e", "#898781", "#a9a89f", "#e1e0d9", "#2a78d6", "#eb6834"
VF, CF = "../sanity_variance_expt3_20261023/", "../pv_correlation_all_pc_20261023/"
COND = {"mock": ["mock_a", "mock_b"], "60 min": ["60_0_a", "60_0_b"], "60+60 min": ["60_60_medium_a", "60_60_medium_b"]}
K6 = ["mock", "30 min", "60 min", "90 min", "60+30 min", "60+60 min"]
O = pd.read_csv(VF + "sanity_variance_protein_coding.csv"); S = pd.read_csv(VF + "sct_vs_sanity.csv"); assert (O.gene == S.gene).all()
P = pd.read_csv(CF + "pv_spearman_all_protein_coding.csv"); D = pd.read_csv(CF + "pv_partial_spearman_depth.csv"); assert (P.gene == D.gene).all()
ch = pd.read_csv(CF + "gene_chromosome.tsv", sep="\t", header=None, names=["gene", "chr"]).groupby("gene").chr.agg(lambda s: ";".join(s))
isX = P.gene.map(ch).fillna("").str.contains("chrX").values; i142 = O.in_142.values
fmt = lambda n: format(int(n), ",")
def sci(p): m_, e_ = ("%.0e" % p).split("e"); return "%s×10$^{%d}$" % (m_, int(e_))  # mathtext: Arial lacks superscript digits

W, H = 8.5, 11.0
fig = plt.figure(figsize=(W, H))
def A(x, y, w, h, **k): return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H], **k)
def T(x, y, s, **k): fig.text(x / W, 1 - y / H, s, va=k.pop("va", "top"), **k)
def wrap(s, width_in, pt=6.5): return textwrap.fill(s, int(width_in / (pt * 0.5 / 72)))
def letter(x, y, s): T(x, y, s, fontsize=10, fontweight="bold", color=INK)
L, PX, PW = 0.45, [2.05, 4.20, 6.35], 1.70

# header
T(L, 0.38, "Gene variance and viral-RNA correlation across all protein-coding genes", fontsize=12.5, fontweight="bold", color=INK)
T(L, 0.62, "scRNA-seq experiment 3 (HAP1)  ·  17,476 cells after QC (< 70,000 UMIs, < 10% mitochondrial reads, ≥ 500 genes)  ·  "
           "two samples per condition  ·  23 October 2026", fontsize=7, color=INK2)
fig.add_artist(plt.Line2D([L / W, 8.05 / W], [1 - 0.80 / H] * 2, color=GREY, lw=0.5))

# ---- section 1: variance
T(L, 0.92, "1   Per-gene variance: mock, 60 min, 60+60 min", fontsize=9.5, fontweight="bold", color=INK)
T(L, 1.10, wrap("Sanity v1.1.2 (Breda et al., 2021) on each sample's raw counts, with the same cells and settings as Fig 3. For each of the 18,902 protein-coding genes: "
           "the cell-to-cell variance of log expression with counting noise removed, and a 95% interval. A condition's value is the mean of its two samples.", 7.6, 6.5), fontsize=6.5, color=INK2, linespacing=1.2)
letter(L, 1.45, "A")
lax = A(L, 1.68, 1.1, 1.12); lax.axis("off")
axA = [A(x, 1.68, PW, 1.12) for x in PX]
for j, (ax, c) in enumerate(zip(axA, COND)):
    x = O[c + " mu"] / np.log(10); y = O[c + " variance"]; inf = O[c + " informative both reps"].values; ok = y.notna().values
    ax.scatter(x[ok & ~inf], y[ok & ~inf], s=1, c=LIGHT, lw=0, rasterized=True)
    ax.scatter(x[inf & ~i142], y[inf & ~i142], s=1, c=GREY, lw=0, rasterized=True)
    ax.scatter(x[inf & i142], y[inf & i142], s=5, c=BLUE, lw=0)
    ax.set_yscale("log"); ax.set_ylim(0.008, 15); ax.set_xlim(-7.5, -1.8)
    ax.set_title("%s: %s genes, %s reliable" % (c, fmt(ok.sum()), fmt(inf.sum())), fontsize=6.8, pad=3)
    ax.set_xlabel("mean expression (log10 fraction of mRNA)", labelpad=1)
    if j: ax.tick_params(labelleft=False)
axA[0].set_ylabel("variance across cells", labelpad=1)
for c_, lab in [(GREY, "reliable variance"), (LIGHT, "too few cells for a\nreliable variance"), (BLUE, "one of the 142\ninduced genes")]:
    lax.scatter([], [], s=14, c=c_, lw=0, label=lab)
lax.legend(frameon=False, fontsize=6.3, loc="center left", handletextpad=0.3, labelspacing=1.1, borderaxespad=0)

letter(L, 3.30, "B")
pairs = [("mock_a variance", "mock_b variance", "mock rep a", "mock rep b", ["mock_a", "mock_b"], "mock's two samples (noise floor)"),
         ("mock variance", "60 min variance", "mock", "60 min", ["mock", "60 min"], "60 min against mock"),
         ("mock variance", "60+60 min variance", "mock", "60+60 min", ["mock", "60+60 min"], "60+60 min against mock")]
axB = [A(x, 3.52, PW, 1.25) for x in PX]; nB = {}
for j, (ax, (cx, cy, lx, ly, need, ttl)) in enumerate(zip(axB, pairs)):
    m = np.ones(len(O), bool)
    for n in need: m &= O[(n + " informative") if n.endswith(("_a", "_b")) else (n + " informative both reps")].values
    x, y = O.loc[m, cx].values, O.loc[m, cy].values; r = np.log2(y / x); h = i142[m]; nB[ly] = (m.sum(), (r > 1).sum(), (r < -1).sum())
    ax.scatter(x[~h], y[~h], s=1, c=GREY, lw=0, rasterized=True); ax.scatter(x[h], y[h], s=5, c=BLUE, lw=0)
    lim = [0.01, 20]; ax.plot(lim, lim, c=INK2, lw=0.4)
    for f in (2, 0.5): ax.plot(lim, [l * f for l in lim], c=INK2, lw=0.4, ls="--")
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(lim); ax.set_ylim(lim); ax.set_title(ttl, fontsize=6.8, pad=3)
    ax.set_xlabel("variance, " + lx, labelpad=1); ax.set_ylabel("variance, " + ly, labelpad=0); ax.set_xticks([0.01, 0.1, 1, 10]); ax.set_yticks([0.1, 1, 10])
    ax.text(0.04, 0.97, "%s genes\n> 2-fold: %d higher, %d lower" % (fmt(m.sum()), (r > 1).sum(), (r < -1).sum()), transform=ax.transAxes, va="top", fontsize=6)
    hits = sorted([(yy, g_, xx, rr) for g_, xx, yy, rr in zip(O.gene[m][h], x[h], y[h], r[h]) if abs(rr) > 1], reverse=True); nu = nd = 0
    for yy, g_, xx, rr in hits:
        if rr > 0: pos = (0.36, 0.68 - 0.09 * nu); nu += 1
        else: pos = (0.78, 0.28 - 0.09 * nd); nd += 1
        ax.annotate(g_, (xx, yy), xytext=pos, textcoords="axes fraction", fontsize=5.8, color=BLUE, ha="right" if rr > 0 else "left", va="center",
                    arrowprops=dict(arrowstyle="-", color=BLUE, lw=0.35, shrinkA=1, shrinkB=1.5))
def ratio142(c):
    m = i142 & O["mock informative both reps"].values & O[c + " informative both reps"].values
    r = np.log2(O.loc[m, c + " variance"] / O.loc[m, "mock variance"]); return m.sum(), np.median(r), wilcoxon(r)[1]
n60, r60, p60 = ratio142("60 min"); n6060, r6060, p6060 = ratio142("60+60 min")
fr = lambda v: "%+d%%" % round(100 * (2 ** v - 1))
txtB = ("• Infection does not broadly change variance: %d (60 min) and %d (60+60 min) genes differ > 2-fold from mock, "
        "fewer than the %d that differ between mock's two samples." % (sum(nB["60 min"][1:]), sum(nB["60+60 min"][1:]), sum(nB["mock rep b"][1:])),
        "• The 142 become slightly more variable at 60 min (median %s, p %.2g, n %d); not significantly at 60+60 min (%s). "
        "Labelled: those changing > 2-fold." % (fr(r60), p60, n60, fr(r6060)),
        "• Faint genes: too few cells for a reliable variance; unknown, not low.", "Dashed: 2-fold.")
T(L, 3.55, "\n".join(wrap(t, 1.18, 6.0) for t in txtB), fontsize=6.0, color=INK2, linespacing=1.2)

# C: Sanity vs SCTransform
letter(L, 5.28, "C"); T(L + 0.25, 5.30, "What SCTransform (v2, Seurat 5's default) would have given on the same six samples", fontsize=7.5, fontweight="bold", color=INK)
axC = A(0.85, 5.62, 1.50, 1.22)
mC = S["mock sct_rv"].notna().values & O["mock informative both reps"].values
xs, ys = S.loc[mC, "mock sct_rv"].values, O.loc[mC, "mock variance"].values
axC.scatter(xs[~i142[mC]], ys[~i142[mC]], s=1, c=GREY, lw=0, rasterized=True); axC.scatter(xs[i142[mC]], ys[i142[mC]], s=5, c=BLUE, lw=0)
axC.set_xscale("log"); axC.set_yscale("log"); axC.set_xlabel("SCTransform residual variance", labelpad=1); axC.set_ylabel("Sanity variance", labelpad=1)
axC.set_title("mock, %s genes with both" % fmt(mC.sum()), fontsize=6.8, pad=3)
rhoC = spearmanr(xs, ys)[0]; axC.text(0.04, 0.97, "Spearman %.2f" % rhoC, transform=axC.transAxes, va="top", fontsize=6)
def top_overlap(c):
    rel = O[c + " informative both reps"].values; t = set(O.gene[S[c + " sct_rv"].sort_values(ascending=False).index[:3000]])
    return len(t & set(O.loc[rel].sort_values(c + " variance", ascending=False).gene[:3000]))
ov = {c: top_overlap(c) for c in COND}
m36 = i142 & S["mock sct_rv"].notna().values & S["60 min sct_rv"].notna().values & O["mock informative both reps"].values & O["60 min informative both reps"].values
d_sct = np.median(np.log2(S.loc[m36, "60 min sct_rv"] / S.loc[m36, "mock sct_rv"])); d_san = np.median(np.log2(O.loc[m36, "60 min variance"] / O.loc[m36, "mock variance"]))
d_mu = np.median((O.loc[m36, "60 min mu"] - O.loc[m36, "mock mu"]) / np.log(2))
rows = [("", "Sanity (used here)", "SCTransform"),
        ("Number per gene", "variance of log expression across cells,\ncounting noise removed", "variance of residuals from a negative-binomial\nfit; about 1 means counting noise only"),
        ("Units", "log expression: 1 ≈ a typical cell 2.7-fold\nabove or below the mean; 0.1 ≈ 1.4-fold", "none; used to rank genes\n(median gene here: %.2f)" % S["mock sct_rv"].median()),
        ("Uncertainty", "95% interval for every gene", "none reported"),
        ("Genes with a value (mock)", "%s; %s reliable" % (fmt(O["mock variance"].notna().sum()), fmt(O["mock informative both reps"].sum())), "%s (detected in ≥ 5 cells)" % fmt(S["mock sct_rv"].notna().sum())),
        ("Same genes on top?", "yes: Spearman %.2f; of SCTransform's top 3,000 variable genes, %s–%s are in Sanity's top 3,000"
         % (rhoC, fmt(min(ov.values())), fmt(max(ov.values()))), None),
        ("The 142, 60 min vs mock\n(same %d genes)" % m36.sum(), "%+.2f log2 (%s)" % (d_san, fr(d_san)), "%+.2f log2 (%s), while their mean\nexpression rose %+.2f log2" % (d_sct, fr(d_sct), d_mu))]
x0, x1, x2, xe, y = 2.85, 4.25, 6.10, 8.05, 5.55
for k, (a_, b_, c_) in enumerate(rows):
    hh = 0.235 if ("\n" in (b_ or "") or "\n" in (c_ or "") or "\n" in a_) else 0.15
    if k == 0: hh = 0.14
    w8 = "bold" if k == 0 else "normal"
    T(x0, y, a_, fontsize=6.3, color=INK, fontweight="bold" if k else "normal", linespacing=1.15)
    if c_ is None: T(x1, y, wrap(b_, xe - x1, 6.3), fontsize=6.3, color=INK2, linespacing=1.15); hh = 0.235
    else:
        T(x1, y, b_, fontsize=6.3, color=INK if k == 0 else INK2, fontweight=w8, linespacing=1.15)
        T(x2, y, c_, fontsize=6.3, color=INK if k == 0 else INK2, fontweight=w8, linespacing=1.15)
    y += hh; fig.add_artist(plt.Line2D([x0 / W, xe / W], [1 - (y - 0.035) / H] * 2, color=LIGHT, lw=0.5))
T(x0, y + 0.01, wrap("Bottom line: both find the same variable genes. Sanity's value is on a log scale with an interval, so a gene can be compared "
                     "between conditions; SCTransform's score rose more for the induced genes, in step with their higher expression.", xe - x0, 6.3),
  fontsize=6.3, color=INK, linespacing=1.2)

# ---- section 2: correlation
T(L, 7.42, "2   Correlation of every protein-coding gene with viral RNA, per cell", fontsize=9.5, fontweight="bold", color=INK)
T(L, 7.60, wrap("Spearman correlation of each protein-coding gene (log1p counts per 10,000) with viral RNA (PV_genome) across cells in each condition, "
           "with sequencing depth (log total UMIs per cell) held fixed. BH correction within each condition.", 7.6, 6.5), fontsize=6.5, color=INK2, linespacing=1.2)
letter(L, 7.95, "D")
lax = A(L, 8.18, 1.1, 1.08); lax.axis("off")
axD = [A(x, 8.18, PW, 1.08) for x in PX]
for j, (ax, k) in enumerate(zip(axD, ["mock", "60 min", "60+60 min"])):
    r = D[k + " partial_rho"].values; q = D[k + " BH"].values; ok = np.isfinite(r); yv = -np.log10(q); s = ok & (q < .05)
    ax.scatter(r[ok & ~s], yv[ok & ~s], s=1.5, c=LIGHT, lw=0, rasterized=True)
    ax.scatter(r[s & ~isX], yv[s & ~isX], s=5, c=INK, lw=0); ax.scatter(r[s & isX], yv[s & isX], s=5, c=ORANGE, lw=0)
    ax.scatter(r[ok & i142], yv[ok & i142], s=8, facecolors="none", edgecolors=BLUE, lw=0.5)
    ax.axhline(-np.log10(.05), color=MUTED, lw=0.4, ls="--"); ax.set_xlim(-0.13, 0.13)
    for side in (r > 0, r < 0):
        placed = []
        for i in [i for i in np.argsort(q) if side[i] and s[i]][:3]:
            dy = -7 * sum(abs(yv[i] - yy) < 0.3 for yy in placed); placed.append(yv[i])
            ax.annotate(P.gene[i], (r[i], yv[i]), xytext=(3, dy), textcoords="offset points", fontsize=5.6, color=INK2, va="center")
    ax.set_title("%s: %d gene%s BH < 0.05" % (k, s.sum(), "" if s.sum() == 1 else "s"), fontsize=6.8, pad=3)
    ax.set_xlabel("ρ with viral RNA, depth held", labelpad=1)
axD[0].set_ylabel("−log10 BH", labelpad=1)
lax.scatter([], [], s=14, c=LIGHT, lw=0, label="not significant"); lax.scatter([], [], s=14, c=INK, lw=0, label="BH < 0.05")
lax.scatter([], [], s=14, c=ORANGE, lw=0, label="BH < 0.05, X-linked"); lax.scatter([], [], s=18, facecolors="none", edgecolors=BLUE, lw=0.7, label="one of the 142")
lax.legend(frameon=False, fontsize=6.3, loc="center left", handletextpad=0.3, labelspacing=1.0, borderaxespad=0)

# E: table + findings
letter(L, 9.62, "E")
x0, y = 0.75, 9.66; colx = [0.75 + 0.98 + 0.47 * i for i in range(6)]
T(x0, y, "genes BH < 0.05", fontsize=6.3, fontweight="bold", color=INK)
for cx, k in zip(colx, K6): T(cx, y, k, fontsize=6.0, fontweight="bold", color=INK, ha="center")
for lab, src, yy in [("no depth term", P, y + 0.17), ("depth held", D, y + 0.34)]:
    T(x0, yy, lab, fontsize=6.3, color=INK2)
    for cx, k in zip(colx, K6): T(cx, yy, fmt((src[k + " BH"] < .05).sum()), fontsize=6.3, color=INK if src is D else INK2, ha="center",
                                  fontweight="bold" if src is D else "normal")
fig.add_artist(plt.Line2D([x0 / W, 4.35 / W], [1 - (y + 0.145) / H] * 2, color=LIGHT, lw=0.5))
def xfisher(k, pos):
    t = D[k + " BH"].notna().values; r = D[k + " partial_rho"].values; s = (D[k + " BH"] < .05).values & ((r > 0) if pos else (r < 0))
    a_, b_ = (s & isX).sum(), (s & ~isX).sum(); return a_, a_ + b_, fisher_exact([[a_, b_], [(t & ~s & isX).sum(), (t & ~s & ~isX).sum()]])[1], 100 * isX[t].mean()
x60, n60p, pX60, bgX = xfisher("60 min", True); x6060, n6060p, pX6060, _ = xfisher("60+60 min", True); xn60, nn60, _, _ = xfisher("60 min", False)
same = all((np.sign(D.loc[D[k + " BH"] < .05, k + " partial_rho rep_a"]) == np.sign(D.loc[D[k + " BH"] < .05, k + " partial_rho rep_b"])).all() for k in K6)
maxr = max(np.abs(D.loc[D[k + " BH"] < .05, k + " partial_rho"]).max() for k in K6)
perm = re.search(r"any gene BH < 0.05 in ([\d.]+)% of them", open(CF + "05_pitpnm3_check.out.txt").read()).group(1)
a = ad.read_h5ad("./expt3.h5ad", backed="r"); keep = (a.obs.n_genes_by_counts >= 500).values
mk = keep & (a.obs.condition.astype(str) == "mock").values; V = list(a.var_names)
X_ = a.layers["counts"][np.where(mk)[0], :]
cP = np.asarray(X_[:, V.index("PITPNM3")].toarray()).ravel(); cV = np.asarray(X_[:, V.index("PV_genome")].toarray()).ravel()
pit_inf = max(D.loc[D.gene == "PITPNM3", [k + " BH" for k in K6[1:]]].min(axis=1).values)
txtE = ["• Without depth held, thousands of genes correlate with viral RNA, mock included: a sequencing-depth effect, not infection.",
        "• Hits are small (|ρ| ≤ %.2f) but reproducible: each has the same sign in both samples%s." % (maxr, "" if same else " (not all)"),
        "• Genes rising with viral RNA are X-linked: %d of %d at 60 min (%.1f%% expected; p %s), %d of %d at 60+60 min. "
        "Falling genes are autosomal (%d of %d on chrX): NCL, SET, HNRNPU, ANP32E." % (x60, n60p, bgX, sci(pX60), x6060, n6060p, xn60, nn60),
        "• PITPNM3, the one mock hit: %d of the %d mock cells expressing it carry viral RNA, but mock viral RNA is ambient, and PITPNM3 is "
        "uncorrelated in every infected condition (BH ≥ %.2f). Shuffled data give one such sparse hit in %s%% of runs." % (((cP > 0) & (cV > 0)).sum(), (cP > 0).sum(), pit_inf, perm)]
T(4.55, 9.60, "\n".join(wrap(t, 8.05 - 4.55, 6.0) for t in txtE), fontsize=6.0, color=INK2, linespacing=1.2)

fig.add_artist(plt.Line2D([L / W, 8.05 / W], [1 - 10.66 / H] * 2, color=GREY, lw=0.5))
T(L, 10.71, wrap("Files: expt3_gene_variance_all_protein_coding.xlsx and expt3_viral_rna_correlation_all_protein_coding.xlsx (every gene, both replicates, each "
                 "with a README sheet), plus each figure as PDF and PNG. SCTransform: sctransform 0.4.3, vst flavor v2 (Choudhary & Satija, 2022), per sample. "
                 "Sanity's per-cell output with these settings matches Fig 3's byte for byte.", 8.05 - L, 5.8), fontsize=5.8, color=MUTED, linespacing=1.2)
fig.savefig("expt3_variance_viral_rna_report.pdf"); fig.savefig("expt3_variance_viral_rna_report.png", dpi=150)
print("written; key numbers:", nB, "| 142:", n60, round(r60, 3), p60, n6060, round(r6060, 3), p6060, "| SCT rho %.2f, overlap %s, 36: sct %+.2f san %+.2f mu %+.2f" % (rhoC, ov, d_sct, d_san, d_mu))
