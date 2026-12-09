#!/usr/bin/env python3
"""Option 3, step 4: for 60_30_medium_b, Sanity values of the kept cells when the excluded cells are removed BEFORE Sanity
(presanity/<floor>/) vs AFTER (the all-cells run), for the 143 genes and PV_genome."""
import numpy as np, pandas as pd
G = pd.read_csv("../r257_fig3_contrast_p_20261012/r257_p_143.csv").gene.tolist() + ["PV_genome"]
full = pd.read_csv("../sanity_expt3_20261012/sanity_out/60_30_medium_b/log_transcription_quotients.txt.gz", sep="\t", index_col=0)
full = full[~full.index.duplicated()].loc[G]
import os
for f in [f for f in ("f_g500", "f_mad3") if os.path.exists("presanity/%s/log_transcription_quotients.txt" % f)]:
    pre = pd.read_csv("presanity/%s/log_transcription_quotients.txt" % f, sep="\t", index_col=0)
    pre = pre[~pre.index.duplicated()].loc[G]
    post = full[pre.columns]
    d = (pre - post).abs()
    md = (pre.mean(1) - post.mean(1)).abs()
    print("%s: %d cells kept | per-cell |diff| median %.4f, 99th pct %.4f, max %.3f | per-gene mean |diff| median %.4f, max %.4f (%s) | per-gene r min %.4f"
          % (f, pre.shape[1], np.nanmedian(d.values), np.nanpercentile(d.values, 99), np.nanmax(d.values), md.median(), md.max(), md.idxmax(),
             min(np.corrcoef(pre.loc[g], post.loc[g])[0, 1] for g in G)))
    print("   for scale: per-gene SD of the kept cells' values, median %.3f" % post.std(1).median())
