"""Adopted by author 10-23 ("let's go depth-held"): 01's Spearman with sequencing depth held fixed. Partial Spearman of gene vs PV_genome given log total UMIs
per cell (the sum of the cell's UMI counts, the same number that scales each cell to per 10,000): ranks of gene, PV and depth; gene and PV
ranks each residualised on depth rank; Pearson of the residuals; p on n-3 df; BH per condition as in 01. Also per sample (rep a, rep b),
ranks taken within the sample. Output: pv_partial_spearman_depth.csv."""
import anndata as ad, numpy as np, pandas as pd
from scipy.stats import rankdata, t as tdist
from statsmodels.stats.multitest import multipletests
MS = "./"
a = ad.read_h5ad(MS + "expt3.h5ad"); a = a[(a.obs.n_genes_by_counts >= 500).values]; assert a.n_obs == 17476
R = pd.read_csv("pv_spearman_all_protein_coding.csv"); V = list(a.var_names); gi = [V.index(g) for g in R.gene]; pvi = V.index("PV_genome")
SHOW = {"mock": "mock", "30/0": "30 min", "60/0": "60 min", "60/30 guhcl": "90 min", "60/30 medium": "60+30 min", "60/60 medium": "60+60 min"}
out = R[["gene", "in_142", "fig3_viral_rna_sig"]].copy()
def resid(M, z):  # residualise columns of M on z (both centred ranks)
    return M - np.outer(z, (z @ M) / (z @ z))
def partial(G, pv, dep):
    """partial Spearman of each column of G with pv given dep"""
    z = rankdata(dep); z -= z.mean()
    y = rankdata(pv); y -= y.mean(); y = resid(y[:, None], z).ravel()
    X = rankdata(G, axis=0); X -= X.mean(axis=0); X = resid(X, z)
    with np.errstate(invalid="ignore", divide="ignore"):
        return (X * y[:, None]).sum(0) / np.sqrt((X ** 2).sum(0) * (y ** 2).sum())
for c, k in SHOW.items():
    sub = a[(a.obs.condition.astype(str) == c).values]; n = sub.n_obs
    dep = np.log(sub.obs.total_counts.values); pv = np.asarray(sub.layers["lognorm"][:, pvi].toarray()).ravel()
    G = sub.layers["lognorm"][:, gi].toarray().astype(np.float64); samp = sub.obs.sample_id.astype(str).values
    rho = partial(G, pv, dep)
    with np.errstate(invalid="ignore", divide="ignore"):
        tt = rho * np.sqrt((n - 3) / (1 - rho ** 2))
    p = 2 * tdist.sf(np.abs(tt), n - 3); ok = np.isfinite(rho); bh = np.full(len(rho), np.nan); bh[ok] = multipletests(p[ok], method="fdr_bh")[1]
    out[k + " partial_rho"] = rho.round(4); out[k + " p"] = p; out[k + " BH"] = bh
    for r, s_ in enumerate(sorted(set(samp))):
        mm = samp == s_; out[k + " partial_rho rep_" + "ab"[r]] = partial(G[mm], pv[mm], dep[mm]).round(4)
    s = bh < .05
    print("%-10s BH<0.05: %4d (+%d / -%d) [01, no depth: %4d] | |rho| median %.3f | 142: %d | Fig 3's 23: %d"
          % (k, s.sum(), (s & (rho > 0)).sum(), (s & (rho < 0)).sum(), (R[k + " BH"] < .05).sum(), np.nanmedian(np.abs(rho)),
             (s & out.in_142).sum(), (s & out.fig3_viral_rna_sig).sum()))
out.to_csv("pv_partial_spearman_depth.csv", index=False)
for k in ["60 min", "60+60 min"]:
    t = out[out[k + " BH"] < .05].sort_values(k + " partial_rho")
    print("%s top +: %s" % (k, ", ".join("%s %+.3f" % (g, r) for g, r in zip(t.gene[::-1][:12][t[k + " partial_rho"][::-1][:12] > 0], t[k + " partial_rho"][::-1][:12][t[k + " partial_rho"][::-1][:12] > 0]))))
    print("%s top -: %s" % (k, ", ".join("%s %+.3f" % (g, r) for g, r in zip(t.gene[:8], t[k + " partial_rho"][:8]))))
