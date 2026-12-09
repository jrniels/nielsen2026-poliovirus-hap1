#!/usr/bin/env python3
""".

Per collection, including the 6 h mock: Spearman rho of collaborator's score and of fraction detected against PV RNA (PV_genome UMIs),
and the rank-based partial rho of each with host UMIs held constant. Every cell, full depth: the `_ds` columns are not read.

Input (read only):../rg61_fig_x_20261201/rg61_per_cell_fig_x.csv.gz ( step 4; 17,811 cells).
  host_umis = UMIs over the 18,902 protein-coding genes; pv_umis = PV_genome UMIs; score_v2, fraction_v2 = collaborator's measures on
  the v2 panel (67 genes), as defined in 's 04_per_cell.py.
Checks: rho and partial rho recomputed here must equal 's rg61_rho_vs_pv.csv (written by a different script) to its 4 dp.
Adds, for reading the annotation: n, two-sided p for rho and for partial rho (t approximation; ties make it approximate), and the
same rho and partial rho within each replicate, since the pooled values mix replicates of different depth.

  ~/Library/jupyterlab-desktop/jlab_server/bin/python3 -I -W ignore 01_full_depth_rho.py | tee 01_full_depth_rho.out.txt
"""
import hashlib
import numpy as np, pandas as pd
from scipy import stats

SRC = "../rg61_fig_x_20261201/"
PER_CELL, RHO = SRC + "rg61_per_cell_fig_x.csv.gz", SRC + "rg61_rho_vs_pv.csv"
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()[:12]
assert md5(PER_CELL) == "702ca95bb01c" and md5(RHO) == "a01c6ad72d6c", "RG61 inputs changed since RG73 was written"

ORDER = ["Mock", "60", "60+30", "60+60", "6 h mock", "6 h"]
KEEP = ["experiment", "collection", "sample", "replicate", "barcode", "host_umis", "pv_umis", "pv_share_pct",
        "genes_detected_v2", "fraction_v2", "score_v2", "fraction_v1", "score_v1"]
D = pd.read_csv(PER_CELL, usecols=KEEP)
n = D.collection.value_counts().reindex(ORDER)
assert list(n) == [2932, 2909, 2633, 3485, 2444, 3408], dict(n)
assert D[["host_umis", "pv_umis", "score_v2", "fraction_v2"]].notna().all().all()   # full depth: every cell has a value


def pspear(y, x, z):
    """Partial Spearman: Pearson partial correlation of the ranks of y and x, ranks of z held constant."""
    ry, rx, rz = (stats.rankdata(t) for t in (y, x, z))
    r = np.corrcoef([ry, rx, rz]); a, b, c = r[0, 1], r[0, 2], r[1, 2]
    return (a - b * c) / np.sqrt((1 - b ** 2) * (1 - c ** 2))


def p_of(r, n, k):
    """Two-sided p for a (partial) correlation r on n cells with k variables held constant: t = r sqrt((n-2-k)/(1-r^2))."""
    df = n - 2 - k
    return 2 * stats.t.sf(abs(r) * np.sqrt(df / (1 - r ** 2)), df)


rows, reps = [], []
for v in ("v2", "v1"):
    for c in ORDER:
        s = D[D.collection == c]
        for meas in ("score", "fraction"):
            y = s["%s_%s" % (meas, v)].values
            rho = stats.spearmanr(y, s.pv_umis).statistic
            prt = pspear(y, s.pv_umis.values, s.host_umis.values)
            within = []
            for rep, t in s.groupby("replicate"):
                yy = t["%s_%s" % (meas, v)].values
                within.append((rep, len(t), stats.spearmanr(yy, t.pv_umis).statistic, pspear(yy, t.pv_umis.values, t.host_umis.values)))
                reps.append(dict(version=v, collection=c, measure=meas, replicate=rep, cells=len(t), rho=within[-1][2],
                                 partial_rho_host_umis_held=within[-1][3]))
            rows.append(dict(version=v, collection=c, measure=meas, cells=len(s),
                             rho=rho, p_rho=p_of(rho, len(s), 0),
                             partial_rho_host_umis_held=prt, p_partial=p_of(prt, len(s), 1),
                             rho_measure_vs_host_umis=stats.spearmanr(y, s.host_umis).statistic,
                             rho_within_replicates_min=min(w[2] for w in within), rho_within_replicates_max=max(w[2] for w in within),
                             partial_within_replicates_min=min(w[3] for w in within), partial_within_replicates_max=max(w[3] for w in within)))
R, P = pd.DataFrame(rows), pd.DataFrame(reps)

# Check against 's own values (a separate script, same cells, unrounded inputs) to its 4 dp.
old = pd.read_csv(RHO).set_index(["version", "collection", "measure"])
chk = R.set_index(["version", "collection", "measure"]).join(old[["rho", "partial_rho_host_controlled", "cells"]], rsuffix="_rg61")
d_rho = (chk.rho - chk.rho_rg61).abs().max(); d_prt = (chk.partial_rho_host_umis_held - chk.partial_rho_host_controlled).abs().max()
assert (chk.cells == chk.cells_rg61).all() and d_rho < 6e-5 and d_prt < 6e-5, (d_rho, d_prt)
print("check vs RG61 rg61_rho_vs_pv.csv: 24 of 24 rows, max |difference| rho %.1e, partial rho %.1e (its 4 dp)" % (d_rho, d_prt))

V2 = R[R.version == "v2"].drop(columns="version")
print("\nv2, every cell, full depth: rho against PV UMIs, and partial rho with host UMIs held constant (replicates pooled)")
show = V2.copy()
for col in ("p_rho", "p_partial"):
    show[col] = show[col].map(lambda p: "%.1e" % p if p < 1e-3 else "%.3f" % p)
print(show.round(3).to_string(index=False))

print("\nwithin replicates, v2 (rho / partial rho):")
for (c, meas), g in P[P.version == "v2"].groupby(["collection", "measure"], sort=False):
    print("  %-8s %-8s " % (c, meas) + "   ".join("%s n=%d: %+.3f / %+.3f" % (r.replicate, r.cells, r.rho, r.partial_rho_host_umis_held)
                                               for r in g.itertuples()))

# Colour scale for: host UMIs per cell, every cell shown in Fig X C and Fig SX.
print("\nhost UMIs per cell (colour scale): range %d to %d over all %d cells; per collection median [min, max]:"
      % (D.host_umis.min(), D.host_umis.max(), len(D)))
for c in ORDER:
    h = D.host_umis[D.collection == c]
    print("  %-8s %6d  [%d, %d]" % (c, h.median(), h.min(), h.max()))

# Pages print rho to 3 dp. Formatting 's 4-dp CSV to 3 dp rounds twice; list where that changes the printed digit.
print("\ndouble rounding (RG61's 4-dp value printed to 3 dp vs the full-precision value), v2:")
hit = 0
for r in R[R.version == "v2"].itertuples():
    for col, label in (("rho", "rho"), ("partial_rho_host_umis_held", "partial rho")):
        full = getattr(r, col); twice = float("%.3f" % float("%.4f" % full))
        if "%+.3f" % full != "%+.3f" % twice:
            hit += 1
            print("  %s %s %s: full precision %.6f prints %+.3f; via the 4-dp CSV it prints %+.3f" % (r.collection, r.measure, label, full, full, twice))
print("  %d of 24 printed v2 values affected" % hit)

R.to_csv("rg73_rho_full_depth.csv", index=False)          # full precision, so 3-dp formatting rounds once
P.to_csv("rg73_rho_full_depth_by_replicate.csv", index=False)
OUT = ["experiment", "collection", "sample", "replicate", "barcode", "host_umis", "pv_umis", "pv_share_pct",
       "genes_detected_v2", "fraction_v2", "score_v2"]
D[OUT].to_csv("rg73_per_cell_fig_x_full_depth_v2.csv.gz", index=False, float_format="%.6g")
print("\nwrote rg73_rho_full_depth.csv (v2 and v1), rg73_rho_full_depth_by_replicate.csv, "
      "rg73_per_cell_fig_x_full_depth_v2.csv.gz (%d cells x %d columns, no down-sampled columns)" % (len(D), len(OUT)))
