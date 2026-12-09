#!/usr/bin/env python3
"""Option 3 with the >= 500-genes floor: the numbers that change downstream if it is adopted dataset-wide.
(a) the two share-rule cells it keeps; (b) Fig 3 BH over the resulting list (142: the 143 less LAMA3); (c) Scrublet counts
on the new base; (d) the co-author's bound (Scrublet-flagged cells excluded) re-run on the new base."""
import sys, numpy as np, pandas as pd
from statsmodels.stats.multitest import multipletests
Q = pd.read_csv("cells_qc.csv.gz")
s19 = Q[Q.share19]
print("(a) share-rule cells kept by the floor:", s19[s19.f_g500][["sample_id", "genes", "total", "PV_share", "paper_qc"]].to_string(index=False))
F = pd.read_csv("fig3_by_floor.csv"); x = F[F.scenario == "paper_qc_g500"].set_index("gene")
g142 = [g for g in x.index if g != "LAMA3"]; assert len(g142) == 142
print("\n(b) Fig 3, paper QC + >= 500 genes, BH across the 142 (own tests):",
      {e: int((multipletests(x.loc[g142, "p_" + e], method="fdr_bh")[1] < 0.05).sum()) for e in ("Infection", "PV", "Time", "GuHCl_removal", "Time_x_GuHCl")})
exec(open("../auc_rule_20261012/auc_rule.py").read().split("ALL = rule(")[0])
key = (a.obs["sample_id"].astype(str) + "|" + a.obs_names).values
Qi = Q.set_index(Q.sample_id + "|" + Q.barcode).loc[key]
keep = Qi.f_g500.values
print("\n(c) post-QC cells %d -> %d; Scrublet-flagged %d -> %d (%.2f%%); flagged among the 41 removed: %d"
      % (a.n_obs, keep.sum(), dbl.sum(), (dbl & keep).sum(), 100 * (dbl & keep).sum() / keep.sum(), (dbl & ~keep).sum()))
B, N = rule(keep), rule(keep & ~dbl)
print("(d) R262 on the new base: induced %d -> %d (+%s -%s); reduced %d -> %d (+%s -%s)" % (
      len(B["up"]), len(N["up"]), ",".join(sorted(N["up"] - B["up"])) or "0", ",".join(sorted(B["up"] - N["up"])) or "0",
      len(B["down"]), len(N["down"]), ",".join(sorted(N["down"] - B["down"])) or "0", ",".join(sorted(B["down"] - N["down"])) or "0"))
mv = sorted((N["up"] ^ B["up"]) | (N["down"] ^ B["down"]))
print("    movers' max |log2FC per 1,000| (new base / without Scrublet): " + ", ".join("%s %.2f/%.2f" % (g, B["LN"].loc[g].abs().max(), N["LN"].loc[g].abs().max()) for g in mv))
