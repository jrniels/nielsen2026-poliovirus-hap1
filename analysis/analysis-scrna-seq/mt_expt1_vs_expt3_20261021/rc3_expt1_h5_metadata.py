#!/usr/bin/env python3
""": methods facts for S2 from expt 1's own h5 metadata — Cell Ranger version, chemistry, reference — and a check that
expt 1's reference is expt 3's (same gene features, same order). python3 rc3_expt1_h5_metadata.py | tee rc3_expt1_h5_metadata.out.txt"""
import os, collections, h5py
E1 = "~/Desktop/cameron lab/scRNA-seq/seurat markdown & analysis/h5 files to share/expt1 h5 files/"
E3 = "~/Desktop/cameron lab/scRNA-seq/txg-macos-v1.3.1/per_sample_outs/mock_A/count/sample_filtered_feature_bc_matrix.h5"
def read(p):
    with h5py.File(p, "r") as h:
        f = h["matrix/features"]
        F = [(a.decode(), b.decode(), c.decode(), g.decode()) for a, b, c, g in zip(f["id"][:], f["name"][:], f["feature_type"][:], f["genome"][:])]
        return F, {k: (v.decode() if isinstance(v, bytes) else str(v)) for k, v in h.attrs.items()}, h["matrix/shape"][:].tolist()
seen = collections.defaultdict(set); cells = []
for fn in sorted(os.listdir(E1)):
    if fn.endswith(".h5"):
        F, A, shape = read(E1 + fn)
        for k in ("software_version", "chemistry_description", "filetype"): seen[k].add(A[k])
        seen["genome"].add(",".join(sorted({x[3] for x in F if x[2] == "Gene Expression"})))
        seen["feature types"].add(",".join(sorted({x[2] for x in F}))); cells.append(shape[1])
print("expt 1: %d h5 files in %s" % (len(cells), E1))
for k, v in seen.items(): print("  %-22s %s" % (k, " | ".join(sorted(v))))
print("  cells per sample: %d to %d (filtered matrices)" % (min(cells), max(cells)))
F1, _, _ = read(E1 + "mock_guhcl_a.h5"); F3, A3, _ = read(E3)
g1 = [x[:2] for x in F1 if x[2] == "Gene Expression"]; g3 = [x[:2] for x in F3 if x[2] == "Gene Expression"]
print("expt 3 (mock_A): %s; gene features %d; expt 1 gene features %d; identical ids and names in order: %s; PV feature: %s"
      % (A3["software_version"], len(g3), len(g1), g1 == g3, [x for x in g1 if x[0].startswith("PV")]))
