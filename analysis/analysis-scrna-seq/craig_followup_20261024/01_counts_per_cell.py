"""collaborator (via author, 10-24): is there a raw-count-per-cell cutoff for reliable cell-to-cell comparison of a gene, and how many protein-coding
genes clear it? Per protein-coding gene (18,902), expt 3 floor-500 cells: mean UMIs per cell and % of cells with >= 1 UMI, overall and per
condition. Counting noise for one gene in one cell is Poisson: with mean m molecules, a 2-fold difference between two cells stands about
2 standard deviations clear of noise when m >= ~12 ((2m - m) / sqrt(m + 2m) >= 2). Also: share of zeros in the all-gene per-cell tables.
Output: 01_counts_per_cell.out.txt, gene_counts_per_cell.csv."""
import anndata as ad, numpy as np, pandas as pd
MS = "./"
PCREF = "~/Desktop/cameron lab/fos 2025/paper figures/drafts/every cell x every protein coding gene.csv"
a = ad.read_h5ad(MS + "expt3.h5ad"); a = a[(a.obs.n_genes_by_counts >= 500).values]; assert a.n_obs == 17476
pc = set(pd.read_csv(PCREF, nrows=0, low_memory=False).columns.str.strip()); V = np.array(a.var_names); gi = np.where(np.isin(V, list(pc)))[0]
X = a.layers["counts"][:, gi].tocsc(); mean = np.asarray(X.mean(0)).ravel(); det = np.asarray((X > 0).mean(0)).ravel()
print("protein-coding genes: %d | cells: %d | median UMIs per cell (all genes): %d" % (len(gi), a.n_obs, np.median(a.obs.total_counts)))
print("\ngenes by average molecules per cell (all 17,476 cells):")
for t in [0.1, 0.5, 1, 2, 5, 12, 20, 50]: print("  >= %5.1f UMI per cell: %6d genes" % (t, (mean >= t).sum()))
print("genes by % of cells with >= 1 molecule:")
for t in [0.01, 0.10, 0.25, 0.50, 0.90]: print("  in >= %3.0f%% of cells: %6d genes" % (100 * t, (det >= t).sum()))
print("genes never detected: %d" % (det == 0).sum())
T = pd.DataFrame({"gene": V[gi], "mean_umi_per_cell": mean.round(3), "pct_cells_detected": (100 * det).round(1)})
cond = a.obs.condition.astype(str).values
for c in ["mock", "60/0", "60/60 medium"]:
    m = cond == c; mc = np.asarray(X[m].mean(0)).ravel(); T[c + " mean_umi"] = mc.round(3); print("%-12s genes with mean >= 12 UMI per cell: %d; >= 1: %d" % (c, (mc >= 12).sum(), (mc >= 1).sum()))
T.sort_values("mean_umi_per_cell", ascending=False).to_csv("gene_counts_per_cell.csv", index=False)
allX = a.layers["counts"]; nz = allX.nnz if hasattr(allX, "nnz") else np.count_nonzero(allX)
print("\nall-gene per-cell tables (%d features x %d cells): %.1f%% of entries are zero" % (a.n_vars, a.n_obs, 100 * (1 - nz / (a.n_vars * a.n_obs))))
print("top 10 genes by molecules per cell:", ", ".join("%s %.0f" % (g, m) for g, m in T.sort_values("mean_umi_per_cell", ascending=False).head(10)[["gene", "mean_umi_per_cell"]].values))
