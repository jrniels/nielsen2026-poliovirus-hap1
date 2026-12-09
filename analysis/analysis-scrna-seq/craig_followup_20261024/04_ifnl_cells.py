"""collaborator (via author, 10-24): only a handful of expt 3 cells have any IFN-lambda transcript. What else is going on in them?
Cells: the 17,476 analysed (floor-500), as in the tables collaborator has. IFN-lambda = IFNL1-4 (those in the dataset). Per IFNL+ cell: condition,
sample, IFNL UMIs, viral RNA, total UMIs, genes, % mt, Scrublet doublet flag, low-X flag (../iqgap1_check_20261023/low_x_flags.csv.gz), and a
panel of innate-immune genes. Comparison: each IFNL+ cell against 50 cells of the same condition closest in total UMIs (depth-matched
controls): per protein-coding gene, % detected in IFNL+ cells vs controls, Fisher's exact test; genes detected in >= 3 IFNL+ cells and
enriched (OR > 1), ranked by p. With so few cells, these are descriptive. Outputs: 04_ifnl_cells.out.txt, ifnl_cells.csv, ifnl_enrichment.csv."""
import anndata as ad, numpy as np, pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu
MS = "./"
PCREF = "~/Desktop/cameron lab/fos 2025/paper figures/drafts/every cell x every protein coding gene.csv"
a = ad.read_h5ad(MS + "expt3.h5ad"); a = a[(a.obs.n_genes_by_counts >= 500).values]; assert a.n_obs == 17476
V = list(a.var_names); C = a.layers["counts"].tocsc(); col = lambda g: np.asarray(C[:, V.index(g)].toarray()).ravel()
IFNL = [g for g in ["IFNL1", "IFNL2", "IFNL3", "IFNL4"] if g in V]; print("IFN-lambda genes in the dataset:", ", ".join(IFNL))
L = np.vstack([col(g) for g in IFNL]).T; pos = L.sum(1) > 0
SHOW = {"mock": "mock", "30/0": "30 min", "60/0": "60 min", "60/30 guhcl": "90 min", "60/30 medium": "60+30 min", "60/60 medium": "60+60 min"}
cond = a.obs.condition.astype(str).map(SHOW).values; tot = a.obs.total_counts.values; pv = col("PV_genome")
lowx = pd.read_csv("../iqgap1_check_20261023/low_x_flags.csv.gz").low_x.values
mt = a.obs["pct_counts_mt"].values if "pct_counts_mt" in a.obs else np.full(a.n_obs, np.nan)
print("IFNL+ cells: %d of %d | per condition: %s" % (pos.sum(), a.n_obs, ", ".join("%s %d" % (k, (pos & (cond == k)).sum()) for k in SHOW.values())))
for g in IFNL: print("  %s: %d cells, UMIs per positive cell %s" % (g, (col(g) > 0).sum(), sorted(col(g)[col(g) > 0].astype(int).tolist(), reverse=True)))
PANEL = ["IFNB1", "IFIT1", "IFIT2", "IFIT3", "ISG15", "MX1", "OASL", "CXCL10", "IRF7", "IRF1", "TNF", "IL6", "CXCL8", "NFKBIA", "FOS", "EGR1", "IQGAP1"]
PANEL = [g for g in PANEL if g in V]
rows = []
for i in np.where(pos)[0]:
    r = dict(cell=a.obs_names[i], sample=a.obs.sample_id.astype(str).values[i], condition=cond[i], **{g: int(L[i, j]) for j, g in enumerate(IFNL)},
             PV_umi=int(pv[i]), total_umi=int(tot[i]), genes=int(a.obs.n_genes_by_counts.values[i]), pct_mt=round(float(mt[i]), 2),
             doublet=bool(a.obs.predicted_doublet.values[i]), low_x=bool(lowx[i]))
    r.update({g: int(col(g)[i]) for g in PANEL}); rows.append(r)
T = pd.DataFrame(rows); T.to_csv("ifnl_cells.csv", index=False); pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40)
print(T.drop(columns=["cell"]).to_string(index=False))
# depth-matched controls
ctrl = set()
for i in np.where(pos)[0]:
    cand = np.where((cond == cond[i]) & ~pos)[0]; ctrl |= set(cand[np.argsort(np.abs(tot[cand] - tot[i]))[:50]])
ctrl = np.array(sorted(ctrl)); ip = np.where(pos)[0]
print("\ncontrols: %d cells | total UMIs median IFNL+ %d vs controls %d (all cells %d) | PV UMIs median IFNL+ %d vs controls %d (p %.2g) | doublets %d/%d vs %.1f%% | low-X %d/%d vs %.1f%%"
      % (len(ctrl), np.median(tot[ip]), np.median(tot[ctrl]), np.median(tot), np.median(pv[ip]), np.median(pv[ctrl]), mannwhitneyu(pv[ip], pv[ctrl])[1],
         a.obs.predicted_doublet.values[ip].sum(), len(ip), 100 * a.obs.predicted_doublet.values[ctrl].mean(), lowx[ip].sum(), len(ip), 100 * lowx[ctrl].mean()))
pc = set(pd.read_csv(PCREF, nrows=0, low_memory=False).columns.str.strip()); gi = [j for j, g in enumerate(V) if g in pc and g not in IFNL]
Dp = np.asarray((C[ip][:, gi] > 0).sum(0)).ravel(); Dc = np.asarray((C[ctrl][:, gi] > 0).sum(0)).ravel()
res = []
for k in np.where(Dp >= 3)[0]:
    orr, p = fisher_exact([[Dp[k], len(ip) - Dp[k]], [Dc[k], len(ctrl) - Dc[k]]])
    if orr > 1: res.append((V[gi[k]], Dp[k], 100 * Dc[k] / len(ctrl), orr, p))
E = pd.DataFrame(res, columns=["gene", "ifnl_pos_cells_detected", "controls_pct_detected", "odds_ratio", "p"]).sort_values("p"); E.to_csv("ifnl_enrichment.csv", index=False)
from statsmodels.stats.multitest import multipletests
if len(E): E["FDR"] = multipletests(E.p, method="fdr_bh")[1]
print("genes more often detected in IFNL+ cells than depth-matched controls (tested %d genes seen in >= 3 IFNL+ cells); top 25:" % len(E))
for _, r in E.head(25).iterrows(): print("  %-10s %d of %d IFNL+ cells vs %.1f%% of controls | OR %.1f | p %.2g | FDR %.2g" % (r.gene, r.ifnl_pos_cells_detected, len(ip), r.controls_pct_detected, r.odds_ratio, r.p, r.FDR))
# addendum: panel genes in the 2 IFNL+ cells against their depth-matched controls; IFN-lambda receptor genes
print("\npanel genes, UMIs: IFNL+ cells (each) vs depth-matched controls (median; %% detected)")
for g in PANEL + ["IFNLR1", "IL10RB"]:
    if g not in V: continue
    x = col(g); print("  %-7s IFNL+ %s | controls median %.0f, detected %.0f%%" % (g, x[ip].astype(int).tolist(), np.median(x[ctrl]), 100 * (x[ctrl] > 0).mean()))
for g in ["IFNLR1", "IL10RB"]:
    if g in V: x = col(g); print("receptor %s: detected in %d cells (%.1f%%) of %d" % (g, (x > 0).sum(), 100 * (x > 0).mean(), a.n_obs))
