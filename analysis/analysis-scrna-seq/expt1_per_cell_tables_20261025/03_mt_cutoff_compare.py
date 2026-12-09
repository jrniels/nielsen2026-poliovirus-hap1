"""author 10-26 (for collaborator): what the 20% mitochondrial cutoff adds over the 10% one. Per condition: cells kept at each cutoff, cells gained, and
median viral RNA (PV_genome per 10,000) among the kept cells at each cutoff. Same files and filter as 01. Output: 03_mt_cutoff_compare.out.txt,
mt_cutoff_comparison.csv."""
import os, numpy as np, pandas as pd, scanpy as sc, scipy.sparse as sp
E1 = "~/Desktop/cameron lab/scRNA-seq/seurat markdown & analysis/h5 files to share/expt1 h5 files/"
COND = {"PV-UnaG_MOI1_GuHCl": "PV-UnaG_hiMOI_GuHCl_", "PV-UnaG_MOI1_hydantoin": "PV-UnaG_hiMOI_Hyd_", "PV-WT_MOI1_GuHCl": "PV-WT_hiMOI_GuHCl_",
        "PV-WT_MOI1_hydantoin": "PV-WT_hiMOI_Hyd_", "mock_GuHCl": "mock_guhcl_", "mock_hydantoin": "mock_hyd_"}
rows = []
for name, pre in COND.items():
    cr = k10 = k20 = 0; pv10, pv20 = [], []
    for rep in "ABC":
        f = [x for x in os.listdir(E1) if x.lower() == (pre + rep).lower() + ".h5"][0]
        a = sc.read_10x_h5(E1 + f); a.var_names_make_unique(); X = sp.csr_matrix(a.X); V = list(a.var_names)
        tot = np.asarray(X.sum(1)).ravel(); mt = np.asarray(X[:, [i for i, v in enumerate(V) if v.startswith("MT-")]].sum(1)).ravel() / tot * 100
        pv = np.asarray(X[:, V.index("PV_genome")].toarray()).ravel() / tot * 1e4
        a10 = (tot < 70000) & (mt < 10); a20 = (tot < 70000) & (mt < 20)
        cr += len(tot); k10 += int(a10.sum()); k20 += int(a20.sum()); pv10 += list(pv[a10]); pv20 += list(pv[a20])
    rows.append(dict(condition=name, cells_cellranger=cr, kept_mt10=k10, kept_mt20=k20, gained=k20 - k10,
                     pct_gained=round(100 * (k20 - k10) / max(k10, 1), 1), median_viral_per10k_mt10=round(np.median(pv10)), median_viral_per10k_mt20=round(np.median(pv20))))
R = pd.DataFrame(rows); R.to_csv("mt_cutoff_comparison.csv", index=False); print(R.to_string(index=False))
