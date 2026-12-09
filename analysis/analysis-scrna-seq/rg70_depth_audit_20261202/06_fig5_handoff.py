#!/usr/bin/env python3
""" step 6: Fig 5 and Table S2 on depth-matched AUC (matching A), in the placed 'Classes' layout, for.
Inputs: step 4's rg70_fig5_model_{unthinned,A}.csv (Fig 5's own model, reproduced exactly on the unthinned AUC), step 2's
per-sample AUC, and the placed Classes sheet (for the earlier DESeq2 column). Also the numbers Fig 5 B and C print.
  ~/Library/jupyterlab-desktop/jlab_server/bin/python3 -I 06_fig5_handoff.py | tee 06_fig5_handoff.out.txt
"""
import numpy as np, pandas as pd

pl = pd.read_csv("input_fig5_classes_placed.csv").set_index("Gene")
u = pd.read_csv("rg70_fig5_model_unthinned.csv").set_index("gene")
a = pd.read_csv("rg70_fig5_model_A.csv").set_index("gene")
assert set(u.index) == set(pl.index) == set(a.index); u = u.loc[pl.index]; a = a.loc[pl.index]   # placed order
assert (u["class"].fillna("None").astype(str).values == pl["AUC class"].fillna("None").astype(str).values).all()
CMP = {"c60": "60 vs mock", "c6030": "60+30 vs mock", "c6060": "60+60 vs mock", "d6030_60": "60+30 vs 60",
       "d6060_6030": "60+60 vs 60+30", "d6060_60": "60+60 vs 60"}
MN = {"Mock": "Mock", "T60": "60", "T6030": "60+30", "T6060": "60+60"}
out = pd.DataFrame(index=a.index)
out["AUC class, depth-matched"] = a["class"].fillna("None").replace("None", "")
out["AUC class, placed (unmatched)"] = pl["AUC class"].fillna("")
out["Earlier class (DESeq2)"] = pl["Earlier class (DESeq2)"]
for k, v in MN.items(): out["Mean log2 AUC, " + v] = a["mean log2 AUC " + k]
for k, v in CMP.items(): out["log2 FC " + v] = a["log2FC " + k]
for k, v in CMP.items(): out["q " + v] = a["q " + k]
out["SE of a comparison"] = a["SE of a comparison"]; out["Moderated df"] = a["moderated df"]
out.index.name = "Gene"
out.to_csv("rg70_fig5_classes_depth_matched.csv")

A = pd.read_csv("rg70_expt3_auc_per1000_by_sample_A.csv", index_col=0)
S = ["mock_A", "mock_B", "60_0_A", "60_0_B", "60_30_medium_A", "60_30_medium_B", "60_60_medium_A", "60_60_medium_B"]
lab = ["Mock A", "Mock B", "60 A", "60 B", "60+30 A", "60+30 B", "60+60 A", "60+60 B"]
pcg = pd.read_csv("input_protein_coding_genes.csv").gene
ps = A.loc[pcg, S].set_axis([l + " AUC per 1,000 cells" for l in lab], axis=1)
ps = pd.concat([ps, np.log2(ps + 1).set_axis([l + " log2(AUC per 1,000 + 1)" for l in lab], axis=1)], axis=1)
ps["Tested (unmatched mean AUC per 1,000 >= 10)"] = np.where(ps.index.isin(a.index), "yes", "no")
ps.index.name = "Gene"; ps.round(5).to_csv("rg70_fig5_per_sample_auc_depth_matched.csv")

cu, ca = pl["AUC class"].fillna("None"), a["class"].fillna("None")
print("classified genes (Fig 5 / Table S2): placed %d -> depth-matched %d" % ((cu != "None").sum(), (ca != "None").sum()))
print("by class:\n" + pd.DataFrame({"placed": cu.value_counts(), "depth-matched": ca.value_counts()}).fillna(0).astype(int).to_string())
print("\nplaced class -> depth-matched class:\n" + pd.crosstab(cu, ca).to_string())
s1 = pd.read_csv("input_table_s1_fold_changes_placed.csv")
ind141 = set(s1.loc[s1.set == "induced", "gene"]); assert len(ind141) == 141
for nm, c in (("placed", cu), ("depth-matched", ca)):
    k = set(c.index[c != "None"])
    print("Fig 5B, %s: %d genes vs the 141 induced of Fig 3: both %d, Fig 5 only %d, Fig 3 only %d"
          % (nm, len(k), len(k & ind141), len(k - ind141), len(ind141 - k)))
rep = ["EGR2", "PIM1", "FA2H", "TXNIP", "FOS", "JUN", "EGR1", "IER2"]
print("\nFig 5C genes, placed -> depth-matched class: " + ", ".join("%s %s -> %s" % (g, cu[g], ca[g]) for g in rep))
lost = ca[(cu != "None") & (ca == "None")].index
d = pd.DataFrame({"log2 FC 60+30": u.loc[lost, "log2FC c6030"], "log2 FC 60+60": u.loc[lost, "log2FC c6060"],
                  "q 60+30": u.loc[lost, "q c6030"], "q 60+60": u.loc[lost, "q c6060"]})
print("\nthe %d genes that leave: placed log2 FC at 60+30 median %.3f (range %.3f-%.3f), at 60+60 median %.3f; "
      "placed q at 60+30 median %.3f, at 60+60 median %.3f" % (len(lost), d["log2 FC 60+30"].median(), d["log2 FC 60+30"].min(),
      d["log2 FC 60+30"].max(), d["log2 FC 60+60"].median(), d["q 60+30"].median(), d["q 60+60"].median()))
kept = ca[(cu != "None") & (ca != "None")].index
print("the %d that stay: placed log2 FC at 60+30 median %.3f" % (len(kept), u.loc[kept, "log2FC c6030"].median()))
print("wrote rg70_fig5_classes_depth_matched.csv (11,908 genes, the Classes layout + the placed class), "
      "rg70_fig5_per_sample_auc_depth_matched.csv (18,902 genes x 8 samples)")
