"""collaborator (via author, 10-23): per-gene variance for every protein-coding gene in mock, 60 min and 60+60 min, scRNA-seq expt 3, from Sanity's
extended output (01). Per sample: mu (mean ln transcription quotient over cells), variance (posterior mean of the cell-to-cell variance of
ln transcription quotient, sampling noise removed) and its 95% credible interval from likelihood.txt (each row is the normalised posterior
over Sanity's 116 variance bins, 0.01-20; its mean reproduces variance.txt, asserted). Informative = 95% interval spans < 1 decade
(upper/lower < 10); otherwise the data barely constrain the variance. Condition value = mean of the two samples. Cells with >= 1 UMI per
gene per sample from expt3.h5ad (floor-500 cells). Outputs: sanity_variance_protein_coding.csv, workbook, figures, 02_variance.out.txt."""
import numpy as np, pandas as pd, anndata as ad, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib import font_manager
from scipy.stats import wilcoxon
FONT = "Arial" if "Arial" in {f.name for f in font_manager.fontManager.ttflist} else "Liberation Sans"
plt.rcParams.update({"font.family": FONT, "font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6,
                     "pdf.fonttype": 42, "axes.edgecolor": "#555555", "xtick.color": "#555555", "ytick.color": "#555555"})
INK, GREY, LIGHT, BLUE = "#52514e", "#b9b8b3", "#e1e0d9", "#2a78d6"
MS = "./"
PCREF = "~/Desktop/cameron lab/fos 2025/paper figures/drafts/every cell x every protein coding gene.csv"
CH = "../pv_correlation_all_pc_20261023/gene_chromosome.tsv"
G142 = "../qc_floor_option3_20261012/auc_rule_genes_floor500.csv"
COND = {"mock": ["mock_a", "mock_b"], "60 min": ["60_0_a", "60_0_b"], "60+60 min": ["60_60_medium_a", "60_60_medium_b"]}

a = ad.read_h5ad(MS + "expt3.h5ad"); keep = (a.obs.n_genes_by_counts >= 500).values; assert keep.sum() == 17476
pc = set(pd.read_csv(PCREF, nrows=0, low_memory=False).columns.str.strip())
genes = np.array([g for g in a.var_names if g in pc]); assert len(genes) == 18902
V = list(a.var_names); gi = np.array([V.index(g) for g in genes])
_r = pd.read_csv(G142); g142 = set(_r.gene[_r.direction.isin(["up", "both"])]); assert len(g142) == 142
ch = pd.read_csv(CH, sep="\t", header=None, names=["gene", "chr"]).groupby("gene").chr.agg(lambda s: ";".join(sorted(s)))
out = pd.DataFrame({"gene": genes, "chromosome": pd.Series(genes).map(ch).fillna("").values, "in_142": np.isin(genes, list(g142))})
A = a[keep]; sid = A.obs.sample_id.astype(str).str.lower().values  # h5ad: mock_A; Sanity files: mock_a
for c, ss in COND.items():
    for s in ss:
        d = "sanity_out/%s/" % s
        assert (sid == s).sum() == sum(1 for _ in open(d + "cellID.txt")), s
        g = [l.strip() for l in open(d + "geneID.txt")]
        mu, var = np.loadtxt(d + "mu.txt"), np.loadtxt(d + "variance.txt")
        L = pd.read_csv(d + "likelihood.txt", sep="\t", index_col=0); grid = L.columns.astype(float).values
        assert list(L.index) == g; P = L.values; assert np.allclose(P.sum(1), 1, atol=1e-4)
        assert np.allclose((P * grid).sum(1), var, rtol=1e-3)
        C = np.cumsum(P, 1); lo = grid[(C < 0.025).sum(1)]; hi = grid[np.minimum((C < 0.975).sum(1), len(grid) - 1)]
        T = pd.DataFrame({"mu": mu, "variance": var, "ci_lo": lo, "ci_hi": hi}, index=g)
        T = T[~T.index.duplicated(keep="first")].reindex(genes)  # 7 names occur twice; first = the h5ad's unsuffixed feature, as Fig 3 (03_long_table.py)
        X = A[sid == s].layers["counts"][:, gi]
        out[s + " cells"] = (sid == s).sum(); out[s + " cells_detected"] = np.asarray((X > 0).sum(0)).ravel()
        for k in T: out[s + " " + k] = T[k].values
        out[s + " informative"] = (T.ci_hi / T.ci_lo < 10).values
    out[c + " mu"] = out[[s + " mu" for s in ss]].mean(1); out[c + " variance"] = out[[s + " variance" for s in ss]].mean(1)
    out[c + " informative both reps"] = out[ss[0] + " informative"] & out[ss[1] + " informative"]
out.to_csv("sanity_variance_protein_coding.csv", index=False)

for c, ss in COND.items():
    inf = out[c + " informative both reps"]
    a_, b_ = np.log10(out.loc[inf, ss[0] + " variance"]), np.log10(out.loc[inf, ss[1] + " variance"])
    print("%-9s genes in Sanity output: %d | informative in both reps: %d | median variance (informative) %.3f | rep a vs b, log10 variance: r %.3f, median |log2 ratio| %.2f"
          % (c, out[c + " variance"].notna().sum(), inf.sum(), out.loc[inf, c + " variance"].median(), np.corrcoef(a_, b_)[0, 1],
             np.median(np.abs(np.log2(out.loc[inf, ss[0] + " variance"] / out.loc[inf, ss[1] + " variance"])))))
for c in ["60 min", "60+60 min"]:
    for lab, m in [("all informative", np.ones(len(out), bool)), ("the 142", out.in_142.values)]:
        m = m & out["mock informative both reps"].values & out[c + " informative both reps"].values
        r = np.log2(out.loc[m, c + " variance"] / out.loc[m, "mock variance"])
        print("%-9s vs mock, %-15s n %5d | median log2 variance ratio %+.3f | > 2-fold up %d, down %d | Wilcoxon p %.2g"
              % (c, lab, m.sum(), np.median(r), (r > 1).sum(), (r < -1).sum(), wilcoxon(r)[1]))
mm = out["mock informative both reps"].values; rr = np.log2(out.loc[mm, "mock_a variance"] / out.loc[mm, "mock_b variance"])
print("mock rep a vs rep b, informative genes %d: > 2-fold apart %d (%.1f%%)" % (mm.sum(), (np.abs(rr) > 1).sum(), 100 * (np.abs(rr) > 1).mean()))
print("informative criterion vs detection (mock_a): median cells detected, informative %.0f, not %.0f"
      % (out.loc[out["mock_a informative"], "mock_a cells_detected"].median(), out.loc[~out["mock_a informative"] & out["mock_a variance"].notna(), "mock_a cells_detected"].median()))
