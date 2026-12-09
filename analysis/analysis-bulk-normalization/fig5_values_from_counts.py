"""Figure 5's bulk RNA-seq values, rebuilt from the raw counts.

  python fig5_values_from_counts.py "<combined folder>" [GENE...]

<combined folder> is "combined - the manuscript's 80 samples" in the 27 October shared-folder package. Two files are read:
  final bulk rnaseq expt combined counts matrix.csv raw counts, one row per gene, one column per library
  final bulk rnaseq expt combined counts matrix - library sizes.csv reads per library over all genes the provider counted
For each gene and library:
  CPM = count / library size (all genes) x 1,000,000
  plotted value = log2(CPM + 1)
Writes fig5_values_from_counts.csv here. Default genes: the 12 immediate-early genes of the expanded figure's heatmap.
Needs pandas and numpy.
"""
import os
import sys

import numpy as np
import pandas as pd

PANEL = ["FOS", "FOSB", "JUN", "JUNB", "EGR1", "EGR2", "EGR3", "IER2", "KLF2", "KLF6", "ATF3", "CCN1"]
M = "final bulk rnaseq expt combined counts matrix"

folder, genes = sys.argv[1], sys.argv[2:] or PANEL
counts = pd.read_csv(os.path.join(folder, M + ".csv"), low_memory=False)
lib = pd.read_csv(os.path.join(folder, M + " - library sizes.csv")).set_index("sample")
rows = counts[counts.gene_name.isin(genes)].set_index("gene_name")
assert rows.index.is_unique and set(rows.index) == set(genes), "each gene must appear once in the matrix"

out = []
for g in genes:
    for s in lib.index:
        n, c = lib.loc[s, "library_size_all_genes"], float(rows.loc[g, s])
        cpm = c / n * 1e6
        out.append({"library": s, "sequencing_run": lib.loc[s, "batch"], "gene": g, "count": c,
                    "library_size_all_genes": n, "CPM": cpm, "log2_CPM_plus_1": np.log2(cpm + 1)})
pd.DataFrame(out).to_csv("fig5_values_from_counts.csv", index=False)
print("fig5_values_from_counts.csv: %d genes x %d libraries" % (len(genes), len(lib)))
