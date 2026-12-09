#!/usr/bin/env python3
"""What the 19 share-rule (PV >= 10% of UMIs) cells look like next to every other infected cell: total UMIs, genes detected,
mitochondrial %, PV share, sample; whether they passed expt3.h5ad's QC; and how far out they sit on the regressor."""
import numpy as np, pandas as pd, scanpy as sc, anndata as ad
SRC = "~/Desktop/cameron lab/scRNA-seq/txg-macos-v1.3.1/per_sample_outs/"
rows = []
for s in ["30_0_A", "30_0_B", "60_0_A", "60_0_B", "60_30_GuHCl_A", "60_30_GuHCl_B", "60_30_medium_A", "60_30_medium_B",
          "60_60_medium_A", "60_60_medium_B"]:
    m = sc.read_10x_h5(SRC + s + "/count/sample_filtered_feature_bc_matrix.h5"); m.var_names_make_unique()
    X = m.X.tocsr(); mt = m.var_names.str.startswith("MT-")
    tot = np.asarray(X.sum(1)).ravel(); pv = np.asarray(X[:, m.var_names.get_loc("PV_genome")].todense()).ravel()
    rows.append(pd.DataFrame({"sample_id": s, "barcode": m.obs_names, "total": tot, "PV": pv,
                              "host": tot - pv, "genes": np.asarray((X > 0).sum(1)).ravel(),
                              "pct_mt": 100 * np.asarray(X[:, mt].sum(1)).ravel() / tot}))
D = pd.concat(rows, ignore_index=True); D["share"] = D.PV / D.total; D["drop"] = D.share >= 0.10
h = ad.read_h5ad("./expt3.h5ad", backed="r")
D["passed_qc"] = (D.sample_id + "|" + D.barcode).isin(set(h.obs.sample_id.astype(str) + "|" + h.obs_names))
L = pd.read_csv("sanity_long_143.csv.gz", usecols=["sample", "barcode", "PV_genome"]).drop_duplicates(["sample", "barcode"])
L["sample_id"] = L["sample"].str.replace("guhcl", "GuHCl"); L["sample_id"] = L.sample_id.str[:-1] + L.sample_id.str[-1].str.upper()
D = D.merge(L[["sample_id", "barcode", "PV_genome"]], on=["sample_id", "barcode"])
o, d = D[~D["drop"]], D[D["drop"]]
q = lambda x: "%s [%s–%s]" % tuple(f"{v:,.0f}" if abs(v) >= 10 else f"{v:.2f}" for v in (x.median(), x.quantile(.05), x.quantile(.95)))
print("infected cells %d | share-rule %d (passed QC %d)" % (len(D), len(d), d.passed_qc.sum()))
print("median [5th–95th pct]       other infected cells           the 19")
for c in ("total", "host", "genes", "pct_mt", "share"):
    print("  %-8s  %-30s %s" % (c, q(o[c]), q(d[c])))
print("  host UMIs of the 19 as a percentile of other infected cells: %s" % ", ".join("%.1f" % (100 * (o.host < v).mean()) for v in sorted(d.host)))
z = (D.PV_genome - o.PV_genome.mean()) / o.PV_genome.std()
print("Sanity PV_genome, in SD from the other cells' mean: the 19 sit at %.1f to %.1f SD (other cells' max %.1f SD)"
      % (z[D["drop"]].min(), z[D["drop"]].max(), z[~D["drop"]].max()))
w = (z ** 2) / (z ** 2).sum()
print("share of the regressor's sum of squares (leverage) carried by the 19: %.0f%% (they are %.2f%% of cells)" % (100 * w[D["drop"]].sum(), 100 * D["drop"].mean()))
print("by sample:", d.sample_id.value_counts().to_dict())
for lim in (200, 500, 1000):
    print("  a minimum of %d genes detected would remove %d of the 19 and %d other infected cells (%d mock cells not checked here)"
          % (lim, (d.genes < lim).sum(), (o.genes < lim).sum(), 0))
d.sort_values("share", ascending=False).to_csv("droplets_19_profile.csv", index=False)
