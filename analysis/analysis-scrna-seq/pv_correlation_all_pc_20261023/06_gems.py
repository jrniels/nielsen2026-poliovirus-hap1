"""author 10-23, "any other gems?": (1) depth-held hits that recur across infected conditions (BH < 0.05 in >= 2 of 5), with signs;
(2) the 142 among the hits; (3) largest variance changes against mock outside the 142 (reliable genes, both conditions). Output: 06_gems.out.txt."""
import numpy as np, pandas as pd
D = pd.read_csv("pv_partial_spearman_depth.csv"); P = pd.read_csv("pv_spearman_all_protein_coding.csv")
ch = pd.read_csv("gene_chromosome.tsv", sep="\t", header=None, names=["gene", "chr"]).groupby("gene").chr.agg(lambda s: ";".join(s))
INF = ["30 min", "60 min", "90 min", "60+30 min", "60+60 min"]
sig = pd.DataFrame({k: D[k + " BH"] < .05 for k in INF}); n = sig.sum(1)
print("hits per number of infected conditions:", n.value_counts().sort_index().to_dict())
for i in D.index[n >= 2].sort_values(key=lambda x: -n[x]):
    print("  %-9s %-6s in %d: %s | %% cells 60 min %.0f" % (D.gene[i], ch.get(D.gene[i], "?"), n[i],
          ", ".join("%s %+.3f" % (k, D.loc[i, k + " partial_rho"]) for k in INF if sig.loc[i, k]), P.loc[i, "60 min pct_cells_expressing"]))
h = D.in_142 & sig.any(axis=1)
F3 = pd.read_csv("../r292_time_centering_20261015/fig3_jrn142_floor500_t90_values.csv", index_col=0)
print("the 142 among hits:", ", ".join("%s (%s; Fig 3 viral RNA coef %+.3f, BH %.2g)" % (D.gene[i], ", ".join("%s %+.3f" % (k, D.loc[i, k + " partial_rho"]) for k in INF if sig.loc[i, k]), F3.loc[D.gene[i], "coef_Viral RNA/cell"], F3.loc[D.gene[i], "BH142_Viral RNA/cell"]) for i in D.index[h]))
print("depth-held hits, %% cells expressing (all infected conditions): median %.0f%%, < 1%%: %d of %d" %
      (np.median([P.loc[i, k + " pct_cells_expressing"] for k in INF for i in D.index[sig[k]]]),
       sum(P.loc[i, k + " pct_cells_expressing"] < 1 for k in INF for i in D.index[sig[k]]), int(sig.values.sum())))
O = pd.read_csv("../sanity_variance_expt3_20261023/sanity_variance_protein_coding.csv")
for c in ["60 min", "60+60 min"]:
    m = O["mock informative both reps"] & O[c + " informative both reps"] & ~O.in_142
    r = np.log2(O.loc[m, c + " variance"] / O.loc[m, "mock variance"]); dmu = (O.loc[m, c + " mu"] - O.loc[m, "mock mu"]) / np.log(2)
    # require both replicates of the condition to sit beyond both mock replicates in the same direction
    lo = O.loc[m, [s + " variance" for s in (["60_0_a", "60_0_b"] if c == "60 min" else ["60_60_medium_a", "60_60_medium_b"])]]
    mk = O.loc[m, ["mock_a variance", "mock_b variance"]]
    up = (lo.min(1) > 2 * mk.max(1)); dn = (lo.max(1) < 0.5 * mk.min(1))
    print("%s vs mock, outside the 142: both reps > 2-fold beyond both mock reps: %d higher, %d lower" % (c, up.sum(), dn.sum()))
    for lab, sel in [("higher", up), ("lower", dn)]:
        g = r[sel].sort_values(ascending=(lab == "lower")).index[:12]
        print("  %s: %s" % (lab, ", ".join("%s %+.1f (mean %+.1f)" % (O.gene[i], r[i], dmu[i]) for i in g)))
