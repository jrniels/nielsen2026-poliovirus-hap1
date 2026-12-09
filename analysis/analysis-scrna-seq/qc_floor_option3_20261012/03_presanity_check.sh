#!/bin/bash
# Option 3, step 4: Sanity on one sample (60_30_medium_b) with cells excluded BEFORE Sanity (paper QC + floor), for
# floors and mad3, to compare with excluding the same cells AFTER Sanity (the all-cells run). 6 threads.
set -e
PY=~/Library/jupyterlab-desktop/jlab_server/bin/python3
for f in f_g500 f_mad3; do
  mkdir -p presanity/$f
  $PY - "$f" <<'PYEOF'
import sys, pandas as pd
f = sys.argv[1]
q = pd.read_csv("cells_qc.csv.gz"); q = q[q.sample_id == "60_30_medium_B"].reset_index(drop=True)
keep = q.index[q.paper_qc & q[f]]
C = pd.read_csv("../sanity_expt3_20261012/counts/60_30_medium_b.txt", sep="\t", index_col=0)
assert C.shape[1] == len(q)
C.iloc[:, keep].to_csv("presanity/%s/counts.txt" % f, sep="\t", index_label="GeneID")
print(f, "cells kept", len(keep), "of", len(q))
PYEOF
  ../tools/sanity_v1.1.2/Sanity_macOS -f presanity/$f/counts.txt -d presanity/$f/ -n 6 > presanity/$f/run.log 2>&1
  grep 'There were' presanity/$f/run.log | head -1; rm presanity/$f/counts.txt presanity/$f/ltq_error_bars.txt
done
