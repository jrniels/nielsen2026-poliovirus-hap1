#!/usr/bin/env python3
"""
Compares the AUC induced lists (the published 228 and the per-cell 142) with a conventional pseudobulk edgeR analysis
of the same cells (02_edger.R). Protein-coding genes only, induced direction only, "any condition" as in the AUC
filter.

Pseudobulk hit: FDR < 0.05 and log2FC >= 1 against mock in at least one of the five conditions (edgeR QL,
~ 0 + condition). The replicate-block design is reported as a sensitivity check.

  python3 03_compare.py | tee 03_compare.out.txt
"""
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
K = ["m30", "m60", "m90", "m60p30", "m60p60"]
NAMES = ["30 min", "60 min", "90 min", "60 + 30 min", "60 + 60 min"]

auc = pd.read_csv(os.path.join(HERE, "auc_all_genes.csv"), index_col=0)
pc = auc.index[auc.protein_coding]
s228, s142 = set(auc.index[auc["in the 228"]]), set(auc.index[auc["in the 142"]])
LN = auc[["log2FC per 1,000 cells " + n for n in NAMES]].set_axis(K, axis=1)
LF = auc[["log2FC as filtered " + n for n in NAMES]].set_axis(K, axis=1)


def load(fn):
    e = pd.read_csv(os.path.join(HERE, fn)).set_index("gene")
    e = e[e.index.isin(pc)]
    fc = e[["logFC_" + k for k in K]].set_axis(K, axis=1)
    fdr = e[["FDR_" + k for k in K]].set_axis(K, axis=1)
    return e, fc, fdr


e, FC, FDR = load("edger_condition.csv")
tested = set(e.index)
hit = ((FDR < 0.05) & (FC >= 1)).any(axis=1)
sig_up = ((FDR < 0.05) & (FC > 0)).any(axis=1)
PB, PBany = set(hit.index[hit]), set(sig_up.index[sig_up])
print("protein-coding genes: %d; tested by edgeR after filterByExpr: %d" % (len(pc), len(tested)))
print("pseudobulk induced hits (FDR < 0.05, log2FC >= 1, any condition): %d" % len(PB))
print("pseudobulk significantly increased at any size (FDR < 0.05, any condition): %d\n" % len(PBany))

for name, S in [("228 (published AUC list)", s228), ("142 (per 1,000 cells)", s142)]:
    print("the %s:" % name)
    print("  pseudobulk hits too:                     %3d of %d (%.0f%%)" % (len(S & PB), len(S), 100 * len(S & PB) / len(S)))
    print("  significant up in pseudobulk, any size:  %3d" % len(S & PBany))
    print("  not tested (below edgeR's expression filter): %d" % len(S - tested))
print()

# the AUC genes pseudobulk does not call a hit: why not
miss = sorted(s142 - PB)
pk = FC.loc[[g for g in miss if g in tested]].max(axis=1)
print("of the 142, not a pseudobulk hit: %d — best pseudobulk log2FC among them %.2f–%.2f (median %.2f)"
      % (len(miss), pk.min(), pk.max(), pk.median()) if len(miss) else "of the 142, every gene is a pseudobulk hit")
for g in miss:
    j = FC.loc[g].idxmax() if g in tested else None
    print("   %-10s best pseudobulk log2FC %s at %s, FDR %s | AUC per-cell peak %.2f"
          % (g, "%.2f" % FC.loc[g, j] if j else "n/a", j, "%.1e" % FDR.loc[g, j] if j else "n/a", LN.loc[g].max()))
miss228 = sorted(s228 - s142 - PB)
print("of the 86 dropped per cell, not a pseudobulk hit: %d of %d" % (len(miss228), len(s228 - s142)))
print()

# the pseudobulk hits the AUC list does not have: why not
extra = sorted(PB - s228)
floor_fail = [g for g in extra if not auc.loc[g, "AUC floor met"]]
fc_fail = [g for g in extra if auc.loc[g, "AUC floor met"]]
print("pseudobulk hits not in the 228: %d" % len(extra))
print("  below the AUC >= 100 floor in every condition: %d (median logCPM %.2f; the 228's median logCPM %.2f)"
      % (len(floor_fail), e.loc[floor_fail, "logCPM"].median(), e.loc[[g for g in s228 if g in tested], "logCPM"].median()))
print("  above the floor but under two-fold on the AUC:  %d (their best AUC log2FC as filtered: median %.2f, max %.2f)"
      % (len(fc_fail), LF.loc[fc_fail].max(axis=1).median(), LF.loc[fc_fail].max(axis=1).max()))
extra142 = sorted(PB - s142)
print("pseudobulk hits not in the 142: %d" % len(extra142))
print()

# do the lists agree at the top? rank by the largest induced log2FC in any condition
auc_rank = LN.loc[sorted(s228)].max(axis=1).sort_values(ascending=False)
pb_rank = FC.loc[sorted(PB)].max(axis=1).sort_values(ascending=False)
pb_rank_expr = FC.loc[[g for g in PB if auc.loc[g, "AUC floor met"]]].max(axis=1).sort_values(ascending=False)
print("top-N agreement (AUC ranked by per-cell peak log2FC; pseudobulk by peak log2FC):")
for n in (10, 25, 50, 100):
    a_top = list(auc_rank.index[:n])
    print("  AUC top %3d: %3d are pseudobulk hits | pseudobulk top %3d: %3d in the 228, %3d in the 142 "
          "| pseudobulk top %3d above the AUC floor: %3d in the 228"
          % (n, len(set(a_top) & PB), n, len(set(pb_rank.index[:n]) & s228), len(set(pb_rank.index[:n]) & s142),
             n, len(set(pb_rank_expr.index[:n]) & s228)))
print()

# how closely the two fold changes track, genes tested and above the AUC floor
common = [g for g in tested if auc.loc[g, "AUC floor met"]]
for k, n in zip(K, NAMES):
    r = np.corrcoef(LN.loc[common, k], FC.loc[common, k])[0, 1]
    sl = np.polyfit(LN.loc[common, k], FC.loc[common, k], 1)[0]
    print("  %-12s Pearson r (AUC per-cell log2FC vs pseudobulk log2FC) = %.3f, slope %.2f, %d genes"
          % (n, r, sl, len(common)))
print()

# sensitivity: replicate as a block
e2, FC2, FDR2 = load("edger_condition_plus_replicate.csv")
PB2 = set(FC2.index[((FDR2 < 0.05) & (FC2 >= 1)).any(axis=1)])
print("sensitivity, ~ condition + replicate: %d pseudobulk hits (%d shared with the primary); of the 142, %d are hits; "
      "of the 228, %d" % (len(PB2), len(PB2 & PB), len(s142 & PB2), len(s228 & PB2)))

rows = pd.DataFrame(index=sorted(PB | s228))
rows["in the 228"] = rows.index.isin(s228)
rows["in the 142"] = rows.index.isin(s142)
rows["pseudobulk hit"] = rows.index.isin(PB)
rows["AUC floor met"] = auc.loc[rows.index, "AUC floor met"].values
rows["AUC per-cell peak log2FC"] = LN.loc[rows.index].max(axis=1).round(3).values
rows["pseudobulk peak log2FC"] = FC.reindex(rows.index).max(axis=1).round(3).values
rows["pseudobulk best FDR"] = FDR.reindex(rows.index).min(axis=1).values
rows["pseudobulk logCPM"] = e["logCPM"].reindex(rows.index).round(2).values
rows.to_csv(os.path.join(HERE, "auc_vs_pseudobulk_genes.csv"))
print("wrote auc_vs_pseudobulk_genes.csv (%d genes: the union of the 228 and the pseudobulk hits)" % len(rows))
