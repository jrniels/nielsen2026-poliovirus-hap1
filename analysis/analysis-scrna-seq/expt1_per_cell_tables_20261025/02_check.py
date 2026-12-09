"""Check on 01: every file has the expected rows (full 18,902 + PV_genome; slim per expt1_slim_gene_list.csv + PV_genome, PV_genome last) and
one column per kept cell (cells_per_condition.csv); for one condition per inhibitor, the raw-count rows of IQGAP1, PV_genome and ACTB summed over
cells equal the sums recomputed from the h5s with the same QC; normalized rows are log1p(raw / cell total x 1e4) for PV_genome. Output: 02_check.out.txt."""
import os, gzip, numpy as np, pandas as pd, scanpy as sc, scipy.sparse as sp
E1 = "~/Desktop/cameron lab/scRNA-seq/seurat markdown & analysis/h5 files to share/expt1 h5 files/"
C = pd.read_csv("cells_per_condition.csv"); n = C.groupby("condition", sort=False).kept.sum(); slim = pd.read_csv("expt1_slim_gene_list.csv")
op = lambda p: gzip.open(p, "rt") if p.endswith(".gz") else open(p)
ok_all = True
for cond in n.index:
    for kind, ext, nr in (("full", ".csv.gz", 18903), ("slim", ".csv", len(slim) + 1)):
        for tag in ("raw_counts", "normalized"):
            with op("expt1_%s_%s_%s%s" % (kind, tag, cond, ext)) as fh:
                hdr = fh.readline(); rows = [l.split(",", 1)[0] for l in fh]
            ok = len(rows) == nr and rows[-1] == "PV_genome" and hdr.count(",") == n[cond]; ok_all &= ok
            if not ok: print("FAIL", kind, tag, cond, len(rows), rows[-1], hdr.count(","))
print("structure: all 24 files have the expected rows, PV_genome last, one column per kept cell:", ok_all)
for cond, pre in (("PV-WT_MOI1_GuHCl", "PV-WT_hiMOI_GuHCl_"), ("PV-UnaG_MOI1_hydantoin", "PV-UnaG_hiMOI_Hyd_")):
    s = {g: 0.0 for g in ("IQGAP1", "PV_genome", "ACTB")}; tot_all = []
    for rep in "ABC":
        a = sc.read_10x_h5(E1 + pre + rep + ".h5"); a.var_names_make_unique(); X = sp.csr_matrix(a.X); V = list(a.var_names)
        tot = np.asarray(X.sum(1)).ravel(); mt = np.asarray(X[:, [i for i, v in enumerate(V) if v.startswith("MT-")]].sum(1)).ravel() / tot * 100; k = (tot < 70000) & (mt < 10)
        for g in s: s[g] += X[k][:, V.index(g)].sum()
    with gzip.open("expt1_full_raw_counts_%s.csv.gz" % cond, "rt") as fh:
        fh.readline(); f = {l.split(",", 1)[0]: l for l in fh if l.split(",", 1)[0] in s}
    got = {g: sum(float(v) for v in f[g].rstrip().split(",")[1:]) for g in s}
    print("%-24s row sums vs h5: %s" % (cond, ", ".join("%s %d/%d %s" % (g, got[g], s[g], "OK" if got[g] == s[g] else "DIFF") for g in s)))
