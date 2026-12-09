"""SCTransform comparison, step 3: what collaborator's planned method (SCTransform, residual variance per gene) gives on the same samples, against
Sanity's variance. Per condition: mean of the two samples' residual_variance (05). Genes: protein-coding, modelled by SCTransform in both
samples. Outputs: sct_vs_sanity.csv, 06_sct_compare.out.txt."""
import numpy as np, pandas as pd
from scipy.stats import spearmanr, wilcoxon
COND = {"mock": ["mock_a", "mock_b"], "60 min": ["60_0_a", "60_0_b"], "60+60 min": ["60_60_medium_a", "60_60_medium_b"]}
O = pd.read_csv("sanity_variance_protein_coding.csv").set_index("gene")
for c, ss in COND.items():
    for s in ss:
        ga = pd.read_csv("sct/%s_gene_attr.csv" % s).set_index("gene")
        O[s + " sct_rv"] = ga.residual_variance.reindex(O.index); O[s + " sct_gmean"] = ga.gmean.reindex(O.index)
    O[c + " sct_rv"] = O[[s + " sct_rv" for s in ss]].mean(1, skipna=False)
O.reset_index()[["gene", "in_142"] + [c for c in O.columns if "sct" in c]].to_csv("sct_vs_sanity.csv", index=False)
for c, ss in COND.items():
    sct = O[c + " sct_rv"]; rel = O[c + " informative both reps"]; both = sct.notna() & rel
    mu = O[c + " mu"]
    print("%-9s SCT modelled (both reps) %d | median residual variance %.2f (genes > 1.5: %d) | vs Sanity (reliable, n %d): Spearman %.2f"
          % (c, sct.notna().sum(), sct.median(), (sct > 1.5).sum(), both.sum(), spearmanr(sct[both], O.loc[both, c + " variance"])[0]))
    print("          dependence on mean expression (Spearman with mean, same genes): SCT residual variance %+.2f | Sanity variance %+.2f"
          % (spearmanr(sct[both], mu[both])[0], spearmanr(O.loc[both, c + " variance"], mu[both])[0]))
    top = sct.sort_values(ascending=False).index[:3000]
    print("          SCT's top 3,000 (Seurat's default variable features): %d have a reliable Sanity variance; %d of them are in Sanity's top 3,000 reliable"
          % (rel[top].sum(), len(set(top) & set(O.loc[rel, c + " variance"].sort_values(ascending=False).index[:3000]))))
    t20 = sct.sort_values(ascending=False).index[:12]; print("          SCT top 12:", ", ".join(t20))
    s20 = O.loc[rel, c + " variance"].sort_values(ascending=False).index[:12]; print("          Sanity top 12 (reliable):", ", ".join(s20))
for c in ["60 min", "60+60 min"]:
    for lab, m in [("all modelled", np.ones(len(O), bool)), ("the 142", O.in_142.values)]:
        m = m & O["mock sct_rv"].notna().values & O[c + " sct_rv"].notna().values
        r = np.log2(O.loc[m, c + " sct_rv"] / O.loc[m, "mock sct_rv"])
        print("SCT %-9s vs mock, %-12s n %5d | median log2 ratio %+.3f | > 2-fold higher %d, lower %d | Wilcoxon p %.2g"
              % (c, lab, m.sum(), np.median(r), (r > 1).sum(), (r < -1).sum(), wilcoxon(r)[1]))
m = O["mock_a sct_rv"].notna() & O["mock_b sct_rv"].notna(); r = np.log2(O.loc[m, "mock_b sct_rv"] / O.loc[m, "mock_a sct_rv"])
print("SCT mock rep b vs rep a: n %d | > 2-fold apart %d (%.1f%%)" % (m.sum(), (np.abs(r) > 1).sum(), 100 * (np.abs(r) > 1).mean()))
# the 142 on both scales, 60 min vs mock, genes with both estimates
m = O.in_142 & O["mock sct_rv"].notna() & O["60 min sct_rv"].notna() & O["mock informative both reps"] & O["60 min informative both reps"]
print("the 142 with both estimates in mock and 60 min (n %d): median log2 change SCT %+.2f, Sanity %+.2f, mean expression (Sanity mu, log2) %+.2f"
      % (m.sum(), np.median(np.log2(O.loc[m, "60 min sct_rv"] / O.loc[m, "mock sct_rv"])), np.median(np.log2(O.loc[m, "60 min variance"] / O.loc[m, "mock variance"])),
         np.median((O.loc[m, "60 min mu"] - O.loc[m, "mock mu"]) / np.log(2))))
