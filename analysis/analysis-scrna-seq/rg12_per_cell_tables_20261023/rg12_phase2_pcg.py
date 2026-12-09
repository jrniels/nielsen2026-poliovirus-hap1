#!/usr/bin/env python3
""" phase 2, protein-coding version. As rg12_phase2.py, but rows are
the 18,902 protein-coding genes (the definition used in every expt 3 analysis: the gene columns of collaborator's "every cell x every protein coding
gene.csv" that are in expt3.h5ad), in h5ad order, plus PV_genome (viral RNA) as the last row. Same 17,476 cells, column labels and layers.
Normalized values are unchanged from phase 2: log1p of counts per 10,000, where each cell's total counts all its molecules.
  python3 rg12_phase2_pcg.py | tee rg12_phase2_pcg.out.txt
"""
import gzip, numpy as np, pandas as pd, anndata as ad
MS = "./"
PCREF = "~/Desktop/cameron lab/fos 2025/paper figures/drafts/every cell x every protein coding gene.csv"
SHEETS = [("mock", "mock"), ("30min", "30/0"), ("60min", "60/0"), ("90min", "60/30 guhcl"), ("60+30min", "60/30 medium"), ("60+60min", "60/60 medium")]
a = ad.read_h5ad(MS + "expt3.h5ad")
F = pd.read_csv("../qc_floor_option3_20261012/expt3_cells_floor500.csv"); assert (F.obs_name.values == a.obs_names.values).all()
keep = F.keep_floor500.values; cond = a.obs["condition"].astype(str).values; sid = a.obs["sample_id"].astype(str).values
pc = set(pd.read_csv(PCREF, nrows=0, low_memory=False).columns.str.strip())
V = a.var_names.to_numpy(); gi = [i for i, g in enumerate(V) if g in pc]; assert len(gi) == 18902
gi.append(list(V).index("PV_genome")); genes = V[gi]; print("rows: %d protein-coding genes + PV_genome" % (len(gi) - 1))
for layer, tag, fmt in (("counts", "raw_counts", "%d"), ("lognorm", "normalized", "%.6g")):
    for name, c in SHEETS:
        m = keep & (cond == c); X = a.layers[layer][m][:, gi]; X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
        cols = ["gene"] + [f"{s} {b}" for s, b in zip(sid[m], a.obs_names[m])]
        out = f"expt3_protein_coding_{tag}_{name}.csv.gz"
        with gzip.open(out, "wt", compresslevel=6) as fh:
            fh.write(",".join(cols) + "\n")
            for i, g in enumerate(genes):
                fh.write(g + "," + ",".join(fmt % v if v != 0 else "0" for v in X[:, i]) + "\n")
        print("%-38s %d rows x %d cells" % (out, len(genes), m.sum()), flush=True)
