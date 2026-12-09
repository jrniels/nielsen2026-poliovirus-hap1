#!/usr/bin/env python3
""": per-cell viral RNA vs gene expression, scRNA-seq expt 3, the 17,476
analysed cells. Values: Sanity log transcription quotients (natural log) from the floor-500 Sanity run behind Fig 3
(../sanity_expt3_floor500_20261013/sanity_long_142.csv.gz), gene and PV_genome; raw UMI counts from expt3.h5ad alongside.
Genes: the 23 significant for Viral RNA/cell in Fig 3 (BH < 0.05,../r292_time_centering_20261015/fig3_jrn142_floor500_t90_values.csv).
Per gene x condition: Spearman and Pearson of gene vs PV (Sanity), % of cells with >= 1 UMI of the gene, Sarle's bimodality coefficient of the
Sanity values (> 0.555 suggests bimodality; note Sanity's posterior means shrink zero-count cells toward the gene's mean, which flattens bimodality).
  python3 01_table_and_summary.py | tee 01_table_and_summary.out.txt -> rg15_per_cell_23genes.csv.gz, rg15_gene_condition_summary.csv
"""
import numpy as np, pandas as pd, anndata as ad
from scipy.stats import spearmanr, pearsonr, skew, kurtosis
NAME = {"mock": "mock", "30_0": "30 min", "60_0": "60 min", "60_30_guhcl": "90 min", "60_30_medium": "60+30 min", "60_60_medium": "60+60 min"}
F3 = pd.read_csv("../r292_time_centering_20261015/fig3_jrn142_floor500_t90_values.csv").set_index("gene")
G23 = F3.index[F3["BH142_Viral RNA/cell"] < 0.05].tolist(); assert len(G23) == 23
L = pd.read_csv("../sanity_expt3_floor500_20261013/sanity_long_142.csv.gz")
L = L[L.gene.isin(G23)]
W = L.pivot_table(index=["sample", "barcode", "treatment", "PV_genome"], columns="gene", values="expression").reset_index()
W.columns.name = None
a = ad.read_h5ad("./expt3.h5ad")
key = a.obs["sample_id"].astype(str).str.replace("GuHCl", "guhcl").str.lower() + "|" + a.obs_names
idx = pd.Series(np.arange(a.n_obs), index=key.values)
rows = idx.loc[(W["sample"] + "|" + W.barcode).values].values
V = list(a.var_names); C = a.layers["counts"][rows][:, [V.index(g) for g in G23 + ["PV_genome"]]]
C = np.asarray(C.toarray() if hasattr(C, "toarray") else C).astype(int)
out = pd.DataFrame({"sample": W["sample"], "condition": W.treatment.map(NAME), "barcode": W.barcode,
                    "PV_sanity": W.PV_genome.round(5), "PV_umi": C[:, -1]})
for j, g in enumerate(G23):
    out[g + "_sanity"] = W[g].round(5); out[g + "_umi"] = C[:, j]
assert len(out) == 17476, len(out)
out.to_csv("rg15_per_cell_23genes.csv.gz", index=False)
print("cells", len(out), "| genes", len(G23), ":", ", ".join(G23))
def bc(x):
    n = len(x); g, k = skew(x), kurtosis(x)
    return (g * g + 1) / (k + 3 * (n - 1) ** 2 / ((n - 2) * (n - 3)))
rows = []
for g in G23:
    for cond, d in list(out.groupby("condition", sort=False)) + [("all infected", out[out.condition != "mock"])]:
        rs, ps = spearmanr(d.PV_sanity, d[g + "_sanity"]); rp = pearsonr(d.PV_sanity, d[g + "_sanity"])[0]
        rows.append({"gene": g, "condition": cond, "cells": len(d), "spearman_rho": rs, "spearman_p": ps, "pearson_r": rp,
                     "pct_cells_umi>=1": 100 * (d[g + "_umi"] > 0).mean(), "bimodality_coef_sanity": bc(d[g + "_sanity"].values),
                     "median_sanity": d[g + "_sanity"].median()})
S = pd.DataFrame(rows)
S["fig3_viral_rna_coef"] = S.gene.map(F3["coef_Viral RNA/cell"]); S["fig3_viral_rna_BH"] = S.gene.map(F3["BH142_Viral RNA/cell"])
S.round(5).to_csv("rg15_gene_condition_summary.csv", index=False)
x = S[S.condition == "all infected"].set_index("gene").sort_values("spearman_rho", ascending=False)
print("\nall infected cells (14,544), gene vs PV (Sanity): rho, % cells expressing, bimodality coefficient, Fig 3 coefficient")
for g, r in x.iterrows():
    print("  %-10s rho %+.3f | %5.1f%% | BC %.3f | Fig 3 %+.3f (BH %.2g)" % (g, r.spearman_rho, r["pct_cells_umi>=1"], r.bimodality_coef_sanity, r.fig3_viral_rna_coef, r.fig3_viral_rna_BH))
for g in ("FOS", "EGR1"):
    print("\n%s by condition: rho | %% expressing | BC" % g)
    for _, r in S[S.gene == g].iterrows():
        print("  %-12s n %4d | rho %+.3f (p %.1e) | %5.1f%% | BC %.3f" % (r.condition, r.cells, r.spearman_rho, r.spearman_p, r["pct_cells_umi>=1"], r.bimodality_coef_sanity))
