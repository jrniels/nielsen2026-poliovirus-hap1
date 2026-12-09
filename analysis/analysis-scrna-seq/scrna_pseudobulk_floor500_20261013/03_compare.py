#!/usr/bin/env python3
"""Is every gene of the adopted 142 (141 induced + TTLL9) significant, and a pseudobulk hit, on the floored cells?
Pseudobulk hit = FDR < 0.05 and log2FC >= 1 vs mock in at least one condition (as../scrna_pseudobulk_20260928/03)."""
import pandas as pd
E = pd.read_csv("edger_condition.csv").set_index("gene")
G = pd.read_csv("../qc_floor_option3_20261012/auc_rule_genes_floor500.csv")
L = G.gene[G.direction.isin(["up", "both"])].tolist(); assert len(L) == 142
cs = ["m30", "m60", "m90", "m60p30", "m60p60"]
inE = [g for g in L if g in E.index]
sig = {g: any(E.loc[g, "FDR_" + c] < 0.05 for c in cs) for g in inE}
hit = {g: any((E.loc[g, "FDR_" + c] < 0.05) and (E.loc[g, "logFC_" + c] >= 1) for c in cs) for g in inE}
print("the adopted 142: in edgeR after filterByExpr %d; FDR < 0.05 vs mock in some condition %d; pseudobulk hits (also log2FC >= 1) %d"
      % (len(inE), sum(sig.values()), sum(hit.values())))
print("  not hits:", {g: round(max(E.loc[g, "logFC_" + c] for c in cs), 2) for g in inE if not hit[g]})
print("  not significant:", [g for g in inE if not sig[g]] or "none", "| missing from edgeR:", [g for g in L if g not in E.index] or "none")
for g in ("ADAM32", "LAMA3", "TTLL9"):
    if g in E.index:
        print("  %-6s min FDR %.2g, max log2FC %.2f" % (g, min(E.loc[g, "FDR_" + c] for c in cs), max(E.loc[g, "logFC_" + c] for c in cs)))
