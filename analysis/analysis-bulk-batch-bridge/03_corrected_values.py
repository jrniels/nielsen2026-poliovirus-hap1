"""Batch-corrected (RUVs, k = 1) values for the bulk figures: Figure 10 (FOS and EGR1 time courses; Figure 5 before the
10-27 renumbering) and Figure S6 (the 12-gene heatmap and the time courses with 0 min).

For each library and gene, from the counts and the fit in 01_bridge_check.py:
  log2(CPM + 1) as the figures now: CPM = count / all reads the provider counted x 10^6
  score the library's position on the technical factor, relative to the mean of the four untreated
                             libraries (library_scores.csv, score_vs_untreated)
  loading the gene's log2 change per unit score (ruvs_gene_loadings.csv)
  corrected log2(CPM + 1) = log2(CPM + 1) - score x loading
  corrected log2FC = corrected value - mean corrected value of the two untreated libraries of the same genotype
So every library is moved to the technical state of the untreated libraries, which is also where run 1 sits.

  python3 03_corrected_values.py | tee 03_corrected_values.out.txt
Writes bulk_values_ruvs_corrected.csv (12 genes x 80 libraries, the columns of fig04_bulk_values.csv plus the inputs and
the corrected values). Deterministic.
"""
import os

import numpy as np
import pandas as pd

MS = os.path.expanduser("~/Desktop/cameron lab/manuscript 2026")
D = os.path.join(MS, "to Craig/20261027 shared folder/for Craig 20261027 (shared folder)",
                 "bulk RNA-seq, Plasmidsaurus (raw counts, all 4 orders)", "combined - the manuscript's 80 samples")
FIG = os.path.join(MS, "figure work/bulk RNA-seq/data/fig04_bulk_values.csv")
M = "final bulk rnaseq expt combined counts matrix"
PANEL = ["FOS", "FOSB", "JUN", "JUNB", "EGR1", "EGR2", "EGR3", "IER2", "KLF2", "KLF6", "ATF3", "CCN1"]

counts = pd.read_csv(os.path.join(D, M + ".csv"), low_memory=False)
lib = pd.read_csv(os.path.join(D, M + " - library sizes.csv")).set_index("sample")
score = pd.read_csv("library_scores.csv", index_col=0)["score_vs_untreated"]
load = pd.read_csv("ruvs_gene_loadings.csv", index_col=0)
fig = pd.read_csv(FIG)
assert len(fig) == 960 and set(fig.gene) == set(PANEL)

rows = counts[counts.gene_name.isin(PANEL)].set_index("gene_id")
assert len(rows) == 12, "each panel gene once"
out = fig[["library", "condition", "timepoint", "batch", "genotype_of_cells", "gene", "shown_in_figure"]].copy()
gid = {g: i for i, g in rows.gene_name.items()}
out["count"] = [float(rows.loc[gid[g], s]) for s, g in zip(out.library, out.gene)]
out["library_size_all_genes"] = lib.loc[out.library, "library_size_all_genes"].values
out["log2_CPM_plus_1"] = np.log2(out["count"] / out["library_size_all_genes"] * 1e6 + 1)
out["ruvs_score"] = score.loc[out.library].values
out["ruvs_loading"] = [load.loc[gid[g], "loading_factor1"] for g in out.gene]
out["log2_CPM_plus_1_corrected"] = out.log2_CPM_plus_1 - out.ruvs_score * out.ruvs_loading
for col, new in (("log2_CPM_plus_1", "log2FC_vs_untreated_same_genotype"),
                 ("log2_CPM_plus_1_corrected", "log2FC_vs_untreated_same_genotype_corrected")):
    ref = out[out.condition.str.startswith("untreated")].groupby(["gene", "genotype_of_cells"])[col].mean()
    out[new] = out[col] - [ref[(g, gt)] for g, gt in zip(out.gene, out.genotype_of_cells)]

# --- checks ---
m = out.merge(fig, on=["library", "gene"], suffixes=("", "_fig"))
d1 = (m.log2_CPM_plus_1 - m.log2_CPM_plus_1_fig).abs().max()
d2 = (m.log2FC_vs_untreated_same_genotype - m.log2FC_vs_untreated_same_genotype_fig).abs().max()
assert d1 < 6e-4 and d2 < 6e-4
print("uncorrected values reproduce fig04_bulk_values.csv (rounded to 4 dp): max difference %.1e (value), %.1e (log2FC)"
      % (d1, d2))
r6 = out.round({"ruvs_score": 6, "ruvs_loading": 6})
d3 = (out.log2_CPM_plus_1 - r6.ruvs_score * r6.ruvs_loading - out.log2_CPM_plus_1_corrected).abs().max()
print("corrected value from the inputs as published (score, loading at 6 dp): max difference %.1e" % d3)
u = out[out.condition.str.startswith("untreated")]
print("untreated: corrected log2FC mean per gene and genotype, max |.| %.1e; untreated values move by at most %.3f"
      % (u.groupby(["gene", "genotype_of_cells"]).log2FC_vs_untreated_same_genotype_corrected.mean().abs().max(),
         (u.log2_CPM_plus_1_corrected - u.log2_CPM_plus_1).abs().max()))
neg = out[out.log2_CPM_plus_1_corrected < 0]
print("corrected log2(CPM + 1) below 0: %d of 960%s" % (len(neg), "" if neg.empty else " (" + ", ".join(
    "%s %s %.2f" % (g, s, v) for g, s, v in zip(neg.gene, neg.library, neg.log2_CPM_plus_1_corrected)) + ")"))
out.round(6).to_csv("bulk_values_ruvs_corrected.csv", index=False)

# --- what changes ---
out["change"] = out.log2FC_vs_untreated_same_genotype_corrected - out.log2FC_vs_untreated_same_genotype
out["group"] = np.where(out.condition.str.startswith("untreated"), "untreated",
                        np.where(out.batch == "JXW36Q", "run 1", "run 2 treated"))
print("\nChange in log2FC vs own-genotype untreated, shown libraries (Figure S6 heatmap; Figure 10 draws a subset):")
sh = out[out.shown_in_figure]
t = sh.pivot_table(index="gene", columns="group", values="change",
                   aggfunc=[lambda z: z.abs().median(), lambda z: z.abs().max()]).loc[PANEL]
t.columns = ["%s |median|" % c for c in t.columns.levels[1]] + ["%s |max|" % c for c in t.columns.levels[1]]
print("   n libraries: " + ", ".join("%s %d" % (k, v) for k, v in sh[sh.gene == "FOS"].group.value_counts().items()))
print(t.round(2).to_string())
for g in ("FOS", "EGR1"):
    x = sh[(sh.gene == g) & (sh.group == "run 2 treated")].change
    print("   %s, run 2 treated: change min %+.2f, median %+.2f, max %+.2f" % (g, x.min(), x.median(), x.max()))

print("\nFigure 10 A and B: +serum aliquots a (run 1), b and c (run 2) of one lysate; spread (max - min) at each timepoint")
ps = out[out.condition == "infection_WT_plusserum"].copy()
ps["tp"] = ps.timepoint.astype(int)
for g in PANEL:
    q = ps[ps.gene == g].groupby("tp")
    before = q.log2_CPM_plus_1.agg(lambda z: z.max() - z.min())
    after = q.log2_CPM_plus_1_corrected.agg(lambda z: z.max() - z.min())
    print("   %-5s " % g + "  ".join("%d min %.2f -> %.2f" % (tp, before[tp], after[tp]) for tp in before.index))

print("\nFOS induction (log2FC vs own-genotype untreated), shown treated libraries, before -> after correction:")
f = out[(out.gene == "FOS") & out.shown_in_figure & (out.group != "untreated")]
for r, g in f.groupby("batch"):
    u, c = g.log2FC_vs_untreated_same_genotype, g.log2FC_vs_untreated_same_genotype_corrected
    print("   %s (%d): median %.2f -> %.2f, max %.2f -> %.2f; share removed where > 1 log2, median %.0f%%; %d of %d above 1 log2 stay above"
          % (r, len(g), u.median(), c.median(), u.max(), c.max(), 100 * ((u - c) / u)[u > 1].median(), (c[u > 1] > 1).sum(), (u > 1).sum()))
z = out[(out.gene == "FOS") & (out.timepoint == 0) & (out.group != "untreated")]
print("   0 min, all %d libraries: log2FC %.2f to %.2f before, %.2f to %.2f after correction; %d of %d above 1 log2 after"
      % (len(z), z.log2FC_vs_untreated_same_genotype.min(), z.log2FC_vs_untreated_same_genotype.max(),
         z.log2FC_vs_untreated_same_genotype_corrected.min(), z.log2FC_vs_untreated_same_genotype_corrected.max(),
         (z.log2FC_vs_untreated_same_genotype_corrected > 1).sum(), len(z)))

print("\nThe genes the scores are read from (host genes in the counts matrix; ERCC and transgene rows excluded):")
H = counts[~(counts.gene_id.astype(str).str.startswith("ERCC-") | (counts.gene_biotype == "transgene"))]
X = H[list(lib.index)].astype(float)
e = (X >= 20).all(axis=1)
print("   %d genes in the matrix; %d detected in at least one library; %d with a read in every library; %d with >= 20 reads in"
      " every library (%d protein-coding), carrying a median %.1f%% of a library's reads"
      % (len(X), (X.sum(axis=1) > 0).sum(), (X > 0).all(axis=1).sum(), e.sum(),
         (H.loc[e.values, "gene_biotype"] == "protein_coding").sum(), 100 * (X[e].sum() / X.sum()).median()))
