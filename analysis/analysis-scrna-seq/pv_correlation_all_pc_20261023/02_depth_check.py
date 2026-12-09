"""Check on 01: is the gene-vs-PV pattern (thousands of weak negatives; ribosomal/mitochondrial positives) explained by sequencing depth
(total UMIs per cell)? Per condition: Spearman of PV_genome (lognorm) and of raw PV UMIs with log total UMIs; each gene's rho with total
UMIs; then, across genes, Pearson of rho(gene, PV) with rho(gene, total UMIs). Uses 01's output; reads expt3.h5ad."""
import anndata as ad, numpy as np, pandas as pd
from scipy.stats import spearmanr, pearsonr
import importlib.util, sys
spec = importlib.util.spec_from_file_location("s01", "01_spearman.py")
src = open("01_spearman.py").read(); fn = src[src.index("def spearman"):src.index("out = pd.DataFrame")]
exec(fn)
from scipy.stats import rankdata, t as tdist
MS = "./"
a = ad.read_h5ad(MS + "expt3.h5ad"); a = a[(a.obs.n_genes_by_counts >= 500).values]; assert a.n_obs == 17476
R = pd.read_csv("pv_spearman_all_protein_coding.csv"); V = list(a.var_names); gi = [V.index(g) for g in R.gene]; pvi = V.index("PV_genome")
SHOW = {"mock": "mock", "30/0": "30 min", "60/0": "60 min", "60/30 guhcl": "90 min", "60/30 medium": "60+30 min", "60/60 medium": "60+60 min"}
for c, k in SHOW.items():
    sub = a[(a.obs.condition.astype(str) == c).values]
    tot = np.log(sub.obs.total_counts.values)
    pvn = np.asarray(sub.layers["lognorm"][:, pvi].toarray()).ravel(); pvr = np.asarray(sub.layers["counts"][:, pvi].toarray()).ravel()
    X = sub.layers["lognorm"][:, gi].toarray().astype(np.float64)
    rd, _ = spearman(X, tot); ok = np.isfinite(rd) & np.isfinite(R[k + " rho"].values)
    print("%-10s rho(PV per 10k, total UMIs) %+.3f | rho(PV UMIs, total UMIs) %+.3f | across genes: r(rho_PV, rho_depth) %+.3f"
          % (k, spearmanr(pvn, tot)[0], spearmanr(pvr, tot)[0], pearsonr(R[k + " rho"].values[ok], rd[ok])[0]))
