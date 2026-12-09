"""collaborator (via author, 10-23): per-cell correlation of every protein-coding gene with viral RNA (PV_genome), scRNA-seq expt 3, the 17,476
floor-500 cells. Values: lognorm layer of expt3.h5ad (log1p of counts per 10,000; Sanity is kept to Fig 3's models, author 10-23). Viral RNA is
<= 0.2% of any cell's UMIs (99th percentile 0.14-0.17% in infected conditions), so it does not distort the per-10,000 normalisation.
Per condition (mock = control: PV detected in 13% of mock cells, ambient) and per sample: Spearman rho of gene vs PV_genome (average ranks
for ties, p from the t-distribution on n-2 df as scipy.stats.spearmanr), BH across the genes with a defined rho in that condition.
No cell-size term. Outputs: pv_spearman_all_protein_coding.csv, 01_spearman.out.txt (summary)."""
import anndata as ad, numpy as np, pandas as pd
from scipy.stats import rankdata, t as tdist
from statsmodels.stats.multitest import multipletests
MS = "./"
PCREF = "~/Desktop/cameron lab/fos 2025/paper figures/drafts/every cell x every protein coding gene.csv"
G142 = "../qc_floor_option3_20261012/auc_rule_genes_floor500.csv"
F3 = "../r292_time_centering_20261015/fig3_jrn142_floor500_t90_values.csv"
ORDER = ["mock", "30/0", "60/0", "60/30 guhcl", "60/30 medium", "60/60 medium"]
SHOW = {"mock": "mock", "30/0": "30 min", "60/0": "60 min", "60/30 guhcl": "90 min", "60/30 medium": "60+30 min", "60/60 medium": "60+60 min"}

a = ad.read_h5ad(MS + "expt3.h5ad")
a = a[(a.obs.n_genes_by_counts >= 500).values]
assert a.n_obs == 17476
pc = set(pd.read_csv(PCREF, nrows=0, low_memory=False).columns.str.strip())
genes = np.array([g for g in a.var_names if g in pc]); assert len(genes) == 18902
V = list(a.var_names); gi = [V.index(g) for g in genes]; pvi = V.index("PV_genome")
_r = pd.read_csv(G142); g142 = set(_r.gene[_r.direction.isin(["up", "both"])]); assert len(g142) == 142  # 141 induced + TTLL9 (both)
f3 = pd.read_csv(F3, index_col=0); assert set(f3.index) == g142; g23 = set(f3.index[f3["BH142_Viral RNA/cell"] < 0.05]); assert len(g23) == 23

def spearman(X, y):
    """rho and two-sided p of each column of X against y (average ranks for ties)."""
    n = len(y); ry = rankdata(y); ry = (ry - ry.mean()) / np.sqrt(((ry - ry.mean()) ** 2).sum())
    R = rankdata(X, axis=0); R -= R.mean(axis=0); s = np.sqrt((R ** 2).sum(axis=0))
    with np.errstate(invalid="ignore", divide="ignore"):
        rho = (R * ry[:, None]).sum(axis=0) / s
        tt = rho * np.sqrt((n - 2) / (1 - rho ** 2))
    return rho, 2 * tdist.sf(np.abs(tt), n - 2)

out = pd.DataFrame({"gene": genes, "in_142": np.isin(genes, list(g142)), "fig3_viral_rna_sig": np.isin(genes, list(g23))})
cond = a.obs.condition.astype(str).values; samp = a.obs.sample_id.astype(str).values
for c in ORDER:
    m = cond == c; sub = a[m]
    X = sub.layers["lognorm"][:, gi]; X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
    y = sub.layers["lognorm"][:, pvi]; y = np.asarray(y.toarray() if hasattr(y, "toarray") else y).ravel()
    k = SHOW[c]
    out[k + " pct_cells_expressing"] = (100 * (X > 0).mean(axis=0)).round(2)
    rho, p = spearman(X.astype(np.float64), y)
    ok = np.isfinite(rho); bh = np.full(len(genes), np.nan); bh[ok] = multipletests(p[ok], method="fdr_bh")[1]
    out[k + " rho"] = rho.round(4); out[k + " p"] = p; out[k + " BH"] = bh
    for r, s in enumerate(sorted(set(samp[m]))):
        mm = samp[m] == s; rr, _ = spearman(X[mm].astype(np.float64), y[mm])
        out[k + " rho rep_" + "ab"[r]] = rr.round(4)
    print("%-10s %5d cells | PV detected %.1f%% | rho defined %d | BH<0.05: %d (+%d / -%d) | |rho| median %.3f, max %.3f | 142: %d sig"
          % (k, m.sum(), 100 * (y > 0).mean(), ok.sum(), (bh < .05).sum(), ((bh < .05) & (rho > 0)).sum(), ((bh < .05) & (rho < 0)).sum(),
             np.nanmedian(np.abs(rho)), np.nanmax(np.abs(rho)), ((bh < .05) & out.in_142.values).sum()))
out.to_csv("pv_spearman_all_protein_coding.csv", index=False)
print("\nwritten pv_spearman_all_protein_coding.csv:", out.shape)
for k in ["60 min", "60+60 min"]:
    t = out.dropna(subset=[k + " rho"]).sort_values(k + " rho")
    print("\n%s: top 10 positive / negative rho (BH):" % k)
    for _, r in pd.concat([t.tail(10)[::-1], t.head(10)]).iterrows():
        print("  %-10s rho %+.3f BH %.2g | rep a %+.3f b %+.3f | %.0f%% cells | 142 %s, Fig3 viral %s"
              % (r.gene, r[k + " rho"], r[k + " BH"], r[k + " rho rep_a"], r[k + " rho rep_b"], r[k + " pct_cells_expressing"], r.in_142, r.fig3_viral_rna_sig))
