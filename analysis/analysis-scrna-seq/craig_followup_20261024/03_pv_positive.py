"""03. Per condition, expt 3 floor-500 cells: % of cells with
>= 1 PV_genome UMI; and the % with zero expected by chance if EVERY cell were infected at the condition's typical level. Each cell's expected
PV count = its total UMIs x the condition's pooled PV share (sum PV / sum UMIs); P(0) = exp(-expected). Also a heterogeneous version (each
cell's rate drawn from the condition's distribution of PV share among PV+ cells, a lower bound on the chance zeros). Output: 03_pv_positive.out.txt."""
import anndata as ad, numpy as np
a = ad.read_h5ad("./expt3.h5ad"); a = a[(a.obs.n_genes_by_counts >= 500).values]; assert a.n_obs == 17476
pv = np.asarray(a.layers["counts"][:, list(a.var_names).index("PV_genome")].toarray()).ravel(); tot = a.obs.total_counts.values.astype(float); cond = a.obs.condition.astype(str).values
SHOW = {"mock": "mock", "30/0": "30 min", "60/0": "60 min", "60/30 guhcl": "90 min", "60/30 medium": "60+30 min", "60/60 medium": "60+60 min"}
rng = np.random.default_rng(20261024)
for c, k in SHOW.items():
    m = cond == c; share = pv[m].sum() / tot[m].sum(); lam = tot[m] * share
    obs0 = 100 * (pv[m] == 0).mean(); exp0 = 100 * np.exp(-lam).mean()
    s_pos = pv[m][pv[m] > 0] / tot[m][pv[m] > 0]; het0 = 100 * np.mean([np.exp(-t * rng.choice(s_pos)) for t in tot[m]])
    print("%-9s cells %d | PV+ (>= 1 UMI) %.1f%% | median PV UMIs %.0f | zero-PV cells: observed %.1f%%, expected by chance if all infected %.1f%% "
          "(same rate) / %.1f%% (varied rate) | implied uninfected %.1f%% (same rate)" % (k, m.sum(), 100 - obs0, np.median(pv[m]), obs0, exp0, het0, max(obs0 - exp0, 0) / (1 - exp0 / 100)))
