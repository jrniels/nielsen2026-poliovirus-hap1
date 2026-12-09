"""author 10-23: is PITPNM3 (depth-held rho +0.10 with viral RNA in mock, the only mock hit) a false positive?
(1) 2 x 2 of PITPNM3 detected vs PV detected in mock, Fisher's exact test. (2) Calibration: PV_genome permuted among cells within each mock
sample (1,000 times, seed 20261023), depth-held partial Spearman for all genes each time (as 03): how often does any gene reach BH < 0.05,
and how do sparse genes behave; PITPNM3's permutation p. Output: 05_pitpnm3_check.out.txt."""
import anndata as ad, numpy as np, pandas as pd
from scipy.stats import rankdata, fisher_exact, t as tdist
from statsmodels.stats.multitest import multipletests
MS = "./"
a = ad.read_h5ad(MS + "expt3.h5ad"); a = a[(a.obs.n_genes_by_counts >= 500).values]; assert a.n_obs == 17476
R = pd.read_csv("pv_partial_spearman_depth.csv"); V = list(a.var_names); gi = [V.index(g) for g in R.gene]; pvi = V.index("PV_genome")
m = a[(a.obs.condition.astype(str) == "mock").values]; n = m.n_obs; samp = m.obs.sample_id.astype(str).values
G = m.layers["lognorm"][:, gi].toarray().astype(np.float64); pv = np.asarray(m.layers["lognorm"][:, pvi].toarray()).ravel()
cnt = np.asarray(m.layers["counts"][:, V.index("PITPNM3")].toarray()).ravel()
z = rankdata(np.log(m.obs.total_counts.values)); z -= z.mean()
def resid(M): return M - np.outer(z, (z @ M) / (z @ z))
X = rankdata(G, axis=0); X -= X.mean(0); X = resid(X); sx = np.sqrt((X ** 2).sum(0)); ok = sx > 0
def stat(y):
    y = rankdata(y); y -= y.mean(); y = resid(y[:, None]).ravel()
    with np.errstate(invalid="ignore", divide="ignore"):
        r = (X * y[:, None]).sum(0) / (sx * np.sqrt((y ** 2).sum()))
    return r
r0 = stat(pv); j = list(R.gene).index("PITPNM3"); print("observed: PITPNM3 depth-held rho %+.4f (03: %+.4f)" % (r0[j], R.loc[j, "mock partial_rho"]))
pa, pp = cnt > 0, pv > 0
tab = [[(pa & pp).sum(), (pa & ~pp).sum()], [(~pa & pp).sum(), (~pa & ~pp).sum()]]
print("mock 2x2: PITPNM3+ cells %d (UMIs per cell: max %d, %d cells with >= 2); of them PV+ %d (%.0f%%) vs PV+ among PITPNM3- %.1f%% | Fisher OR %.1f, p %.2g"
      % (pa.sum(), cnt.max(), (cnt >= 2).sum(), tab[0][0], 100 * tab[0][0] / pa.sum(), 100 * tab[1][0] / (~pa).sum(), *fisher_exact(tab)))
for s in sorted(set(samp)):
    q = samp == s; print("  %s: PITPNM3+ %d, of them PV+ %d; PV+ overall %.1f%%" % (s, (pa & q).sum(), (pa & pp & q).sum(), 100 * pp[q].mean()))
rng = np.random.default_rng(20261023); B = 1000; nsig = np.zeros(B, int); hitpct = []; pit = np.zeros(B)
pct = 100 * (G > 0).mean(0)
for b in range(B):
    y = pv.copy()
    for s in set(samp): q = np.where(samp == s)[0]; y[q] = rng.permutation(y[q])
    r = stat(y); pit[b] = r[j]
    with np.errstate(invalid="ignore", divide="ignore"): p = 2 * tdist.sf(np.abs(r * np.sqrt((n - 3) / (1 - r ** 2))), n - 3)
    f = np.isfinite(p); bh = multipletests(p[f], method="fdr_bh")[1]; s_ = np.zeros(len(p), bool); s_[np.where(f)[0][bh < .05]] = True
    nsig[b] = s_.sum(); hitpct += list(pct[s_])
print("permutations %d: any gene BH < 0.05 in %.1f%% of them (mean %.2f genes); hits' %% cells expressing: median %.1f%%"
      % (B, 100 * (nsig > 0).mean(), nsig.mean(), np.median(hitpct) if hitpct else np.nan))
print("PITPNM3 permutation p (two-sided, |rho| >= observed): %d of %d" % ((np.abs(pit) >= abs(r0[j])).sum(), B))
