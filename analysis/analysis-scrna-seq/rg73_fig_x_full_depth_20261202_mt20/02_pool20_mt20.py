#!/usr/bin/env python3
""" variant: Fig 6 A-C and S4 at < 20% mtRNA on the 20% gene pool's v2 panel (64 genes,
../rg61_fig_x_20261201_mt20/mt20/rg61_membership_v2_all_auc_pool20.csv). 2026-12-06.
01_per_cell_and_rho_mt20.py's definitions (per_cell, measures, rho, its md5 gates) are executed unchanged up to its 10% check;
only the panel differs. Writes mt20_pool20/: rg73_per_cell_fig_x_full_depth_v2.csv.gz, rg73_rho_full_depth.csv,
rg73_rho_full_depth_by_replicate.csv. Check: the panel-independent columns (cells, host UMIs, PV UMIs, PV share) equal mt20/'s.
  ~/Library/jupyterlab-desktop/jlab_server/bin/python3 -I -W ignore 02_pool20_mt20.py | tee 02_pool20_mt20.out.txt
"""
import hashlib, os, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "01_per_cell_and_rho_mt20.py")
src = open(SRC).read(); cut = "\n# check at 10%\n"
assert src.count(cut) == 1
ns = {"__file__": SRC}
exec(compile(src.split(cut)[0], SRC, "exec"), ns)
SC, OUT, ORDER = ns["SC"], ns["OUT"], ns["ORDER"]
POOL = SC + "rg61_fig_x_20261201_mt20/mt20/rg61_membership_v2_all_auc_pool20.csv"
print("md5", {os.path.basename(f): hashlib.md5(open(f, "rb").read()).hexdigest()[:12] for f in (SRC, POOL)})
v = pd.read_csv(POOL, index_col=0)
P = list(v.index[v.member]); assert len(P) == 64
D = ns["per_cell"](SC + "qc_floor_option3_20261012_mt20/expt3_mt20.h5ad", None, "_mt20", P)
os.makedirs(os.path.join(HERE, "mt20_pool20"), exist_ok=True)
f = os.path.join(HERE, "mt20_pool20", "rg73_per_cell_fig_x_full_depth_v2.csv.gz")
D[OUT].to_csv(f, index=False, float_format="%.6g")
A = pd.read_csv(f); M = pd.read_csv(os.path.join(HERE, "mt20", "rg73_per_cell_fig_x_full_depth_v2.csv.gz"))
same = ["experiment", "collection", "sample", "replicate", "barcode", "host_umis", "pv_umis", "pv_share_pct"]
assert A[same].equals(M[same]), "panel-independent columns differ from mt20/"
print("check: cells, host UMIs, PV UMIs and PV share equal mt20/'s (%d cells)" % len(A))
R, Pr = ns["rho"](A)   # from the CSV, as
R.to_csv(os.path.join(HERE, "mt20_pool20", "rg73_rho_full_depth.csv"), index=False)
Pr.to_csv(os.path.join(HERE, "mt20_pool20", "rg73_rho_full_depth_by_replicate.csv"), index=False)
R66 = pd.read_csv(os.path.join(HERE, "mt20", "rg73_rho_full_depth.csv"))
c = R.merge(R66, on=["collection", "measure"], suffixes=("_64", "_66"))
print("\nv2 at 20%, every cell, full depth: 66-gene panel (10% pool) -> 64-gene panel (20% pool):")
for r in c.itertuples():
    print("  %-8s %-8s rho %+.3f -> %+.3f | partial %+.3f -> %+.3f (p %.1e)" % (r.collection, r.measure, r.rho_66, r.rho_64,
          r.partial_rho_host_umis_held_66, r.partial_rho_host_umis_held_64, r.p_partial_64))
print("wrote mt20_pool20/rg73_per_cell_fig_x_full_depth_v2.csv.gz, rg73_rho_full_depth.csv, rg73_rho_full_depth_by_replicate.csv")
