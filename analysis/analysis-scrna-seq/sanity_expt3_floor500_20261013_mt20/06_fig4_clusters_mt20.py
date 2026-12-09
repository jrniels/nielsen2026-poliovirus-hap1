#!/usr/bin/env python3
""", step 6: Fig 4's tree and clusters at < 20% mtRNA. 2026-12-06.
build_fig4.py (figure work/main 8pt 20261120/) draws A-B from current/Figure 04/data curated for craig/Figure 4 data.xlsx:
complete linkage (scipy) on three coefficients per gene (PV-stock exposure, viral RNA/cell, time; the model centred at 90 min),
cut into 4 clusters. This applies the same to the t90 value files.
Check: on the 10% file ('s fig3_jrn142_floor500_t90_values.csv) the coefficients, leaf order and clusters equal the
workbook's 'A, B plotted' sheet. Then 20%: cluster sizes, a cross-table against the 10% clusters, and the genes that move.
At 20% the clusters keep fcluster's numbering (they do not map one to one onto the 10% clusters). Writes fig4_clusters_mt20.csv.
  ~/Library/jupyterlab-desktop/jlab_server/bin/python3 -I 06_fig4_clusters_mt20.py | tee 06_fig4_clusters_mt20.out.txt
"""
import hashlib, os, numpy as np, pandas as pd
from scipy.cluster.hierarchy import linkage, dendrogram, fcluster

HERE = os.path.dirname(os.path.abspath(__file__))
WB = "./current/Figure 04/data curated for craig/Figure 4 data.xlsx"
V10 = os.path.join(HERE, "..", "r292_time_centering_20261015", "fig3_jrn142_floor500_t90_values.csv")
V20 = os.path.join(HERE, "fig3_jrn142_floor500_t90_values_mt20.csv")
MD5 = {WB: "3dea16aae7942fd01a2c400ee6772ab7", V10: "fe94aeeec8984e0e97590517368ed2d3", V20: "499c2d5bbbce5e41ac2248171c96c3c6"}
for p, h in MD5.items():
    assert hashlib.md5(open(p, "rb").read()).hexdigest() == h, "input changed on disk: " + p
EFF = {"PV-stock exposure": "Infection", "viral RNA/cell": "Viral RNA/cell", "time": "Time"}


def tree(path):
    v = pd.read_csv(path).set_index("gene")
    X = v[["coef_" + c for c in EFF.values()]].values
    Z = linkage(X, "complete")
    return v, [v.index[i] for i in dendrogram(Z, no_plot=True)["leaves"]], pd.Series(fcluster(Z, 4, "maxclust"), index=v.index)


A = pd.read_excel(WB, sheet_name="A, B plotted").set_index("gene")
v10, leaves10, k10 = tree(V10)
assert set(v10.index) == set(A.index) and len(A) == 142
for e, c in EFF.items():
    assert np.allclose(v10.loc[A.index, "coef_" + c].values, A[e + ": coefficient"].values, rtol=1e-9), e
assert leaves10 == A.sort_values("row order").index.tolist()
ct = pd.crosstab(k10.loc[A.index], A.cluster)
assert (ct.values == np.diag(np.diag(ct.values))).all() and sorted(np.diag(ct.values)) == sorted([11, 5, 19, 107])
m10 = {f: int(ct.columns[ct.loc[f].values.argmax()]) for f in ct.index}           # fcluster number -> the workbook's cluster
k10 = k10.map(m10)
print("check: at 10%% the coefficients, leaf order and 4 clusters equal 'Figure 4 data.xlsx' (sizes %s)"
      % dict(sorted(k10.value_counts().items())))

v20, leaves20, k20 = tree(V20)
both = [g for g in v20.index if g in k10.index]
sizes20 = k20.value_counts().sort_index()
print("20%%: the 4-cluster cut (fcluster numbering, not matched to 10%%) has sizes %s; 10%% (the workbook's numbering) %s"
      % (dict(sizes20.items()), dict(sorted(k10.value_counts().items()))))
print("cross-table, 141 shared genes (rows: 20% cluster; columns: 10% cluster):"); print(pd.crosstab(k20.loc[both], k10.loc[both]).to_string())
for f, nf in sizes20.items():
    if nf <= 20:
        print("  20%% cluster %d (%d genes): %s" % (f, nf, ", ".join("%s (10%%: %s)" % (g, k10.get(g, "-")) for g in v20.index[k20 == f])))
# how close the top of each tree is to a tie: merge heights at the 4-cluster cut
for lab, path in (("10%", V10), ("20%", V20)):
    v = pd.read_csv(path).set_index("gene"); Z = linkage(v[["coef_" + c for c in EFF.values()]].values, "complete")
    print("%s: the last four merge heights %s (the cut at 4 clusters falls between the 4th- and 3rd-last)" % (lab, np.round(Z[-4:, 2], 3).tolist()))
pairs = [(i, j) for i in range(len(both)) for j in range(i + 1, len(both))]
a10, a20 = k10.loc[both].values, k20.loc[both].values
agree = np.mean([(a10[i] == a10[j]) == (a20[i] == a20[j]) for i, j in pairs])
print("pairs of shared genes placed together (or apart) at both thresholds: %.1f%%" % (100 * agree))
# is it the coefficients or the one-gene list change? cluster only the 141 shared genes at each threshold
def cut(path, genes):
    v = pd.read_csv(path).set_index("gene").loc[genes]
    return pd.Series(fcluster(linkage(v[["coef_" + c for c in EFF.values()]].values, "complete"), 4, "maxclust"), index=genes)
c10, c20 = cut(V10, both), cut(V20, both)
agree2 = np.mean([(c10.values[i] == c10.values[j]) == (c20.values[i] == c20.values[j]) for i, j in pairs])
agree10 = np.mean([(c10.values[i] == c10.values[j]) == (a10[i] == a10[j]) for i, j in pairs])
print("141 shared genes only: 10%% sizes %s, 20%% sizes %s; pair agreement 10%% vs 20%% %.1f%%; at 10%%, 141 vs 142 genes %.1f%%"
      % (sorted(c10.value_counts().tolist()), sorted(c20.value_counts().tolist()), 100 * agree2, 100 * agree10))
print("added at 20%%: %s in 20%% cluster %s | dropped: %s (10%% cluster %s)" % (
    [g for g in v20.index if g not in k10.index], [int(k20[g]) for g in v20.index if g not in k10.index],
    [g for g in k10.index if g not in v20.index], [int(k10[g]) for g in k10.index if g not in v20.index]))
pd.DataFrame({"cluster_20_fcluster": k20, "leaf_order_20": pd.Series(range(1, len(leaves20) + 1), index=leaves20),
              "cluster_10_workbook": k10.reindex(v20.index)}).rename_axis("gene").to_csv(os.path.join(HERE, "fig4_clusters_mt20.csv"))
print("wrote fig4_clusters_mt20.csv")
