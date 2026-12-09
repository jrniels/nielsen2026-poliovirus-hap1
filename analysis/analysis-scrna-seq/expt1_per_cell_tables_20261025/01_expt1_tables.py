#!/usr/bin/env python3
"""collaborator (via author, 10-25): "the RNAseq data for 6h MOI of 1 with UnaG and WT virus" (scRNA-seq expt 1). Per-cell tables in the layout of
the expt 3 tables he has (genes as rows, one column per cell labelled "<sample> <barcode>", one file per condition, replicates A-C together).
Conditions: PV-UnaG MOI 1 and PV-WT MOI 1, each with GuHCl and with hydantoin (every expt 1 sample carries one inhibitor), plus the two
mocks for reference. Files: the 24 expt 1 h5s with correct MOI labels (../mt_expt1_vs_expt3_20261021/stage_mt.py). Cells: the dissertation's
expt 1 QC (figures/01.../expt1_processing_qc_auc.ipynb: total UMIs < 70,000 and % mt < MT_MAX; MT_MAX from the environment, default 10 —
the notebook keeps 10 as the primary analysis and 20 as a variant. Files from a 20% run carry an _mt20 suffix). Rows: full = the 18,902 protein-coding genes
(the expt 3 definition) + PV_genome; slim = protein-coding genes averaging >= 1 UMI per cell over all exported cells + PV_genome. The
protein-coding filter applies to host genes; viral RNA stays.
Layers: raw counts; normalized = log1p of counts per 10,000 (each cell's total over all its molecules). Outputs: expt1_<full|slim>_*.csv(.gz),
expt1_slim_gene_list.csv, cells_per_condition.csv, README_for_expt1_tables.txt, 01_expt1_tables.out.txt (each with the suffix)."""
import os, gzip, numpy as np, pandas as pd, scanpy as sc, scipy.sparse as sp
MT_MAX = float(os.environ.get("MT_MAX", "10")); SUF = "" if MT_MAX == 10 else "_mt%g" % MT_MAX
E1 = "~/Desktop/cameron lab/scRNA-seq/seurat markdown & analysis/h5 files to share/expt1 h5 files/"
PCREF = "~/Desktop/cameron lab/fos 2025/paper figures/drafts/every cell x every protein coding gene.csv"
COND = {"PV-UnaG_MOI1_GuHCl": "PV-UnaG_hiMOI_GuHCl_", "PV-UnaG_MOI1_hydantoin": "PV-UnaG_hiMOI_Hyd_", "PV-WT_MOI1_GuHCl": "PV-WT_hiMOI_GuHCl_",
        "PV-WT_MOI1_hydantoin": "PV-WT_hiMOI_Hyd_", "mock_GuHCl": "mock_guhcl_", "mock_hydantoin": "mock_hyd_"}
pc = set(pd.read_csv(PCREF, nrows=0, low_memory=False).columns.str.strip())
data, cnt = {}, []
for name, pre in COND.items():
    mats, labs = [], []
    for rep in "ABC":
        f = [x for x in os.listdir(E1) if x.lower() == (pre + rep).lower() + ".h5"]; assert len(f) == 1, (pre, rep, f)
        a = sc.read_10x_h5(E1 + f[0]); a.var_names_make_unique(); X = sp.csr_matrix(a.X).astype(np.float32); V = np.array(a.var_names)
        tot = np.asarray(X.sum(1)).ravel(); mt = np.asarray(X[:, np.where(np.char.startswith(V.astype(str), "MT-"))[0]].sum(1)).ravel() / tot * 100
        k = (tot < 70000) & (mt < MT_MAX); cnt.append(dict(condition=name, sample=f[0][:-3], cells_cellranger=len(tot), kept=int(k.sum())))
        mats.append((X[k], tot[k])); labs += ["%s %s" % (f[0][:-3], b) for b in a.obs_names[k]]
    data[name] = (sp.vstack([m for m, _ in mats]).tocsr(), np.concatenate([t for _, t in mats]), labs)
genes = V; gi = np.array([i for i, g in enumerate(genes) if g in pc]); assert len(gi) == 18902; pvi = list(genes).index("PV_genome")
C = pd.DataFrame(cnt); C.to_csv("cells_per_condition%s.csv" % SUF, index=False); print(C.groupby("condition", sort=False)[["cells_cellranger", "kept"]].sum().to_string())
allX = sp.vstack([data[n][0] for n in COND]); mean = np.asarray(allX[:, gi].mean(0)).ravel()
slim = gi[mean >= 1][np.argsort(-mean[mean >= 1])]; pd.DataFrame({"gene": genes[slim], "mean_umi_per_cell": np.sort(mean[mean >= 1])[::-1].round(3)}).to_csv("expt1_slim_gene_list%s.csv" % SUF, index=False)
print("MT cutoff: %g%%" % MT_MAX)
print("rows: full %d protein-coding + PV_genome; slim %d (mean >= 1 UMI per cell over all %d exported cells) + PV_genome" % (len(gi), len(slim), allX.shape[0]))
def write(path, M, rows, labs, fmt):
    op = gzip.open(path, "wt", compresslevel=6) if path.endswith(".gz") else open(path, "w")
    with op as fh:
        fh.write(",".join(["gene"] + labs) + "\n")
        for j, r in enumerate(rows): fh.write(genes[r] + "," + ",".join(fmt % v if v != 0 else "0" for v in M[:, j]) + "\n")
for name in COND:
    X, tot, labs = data[name]
    for kind, rows in (("full", list(gi) + [pvi]), ("slim", list(slim) + [pvi])):
        R = X[:, rows].toarray(); Nn = np.log1p(R / tot[:, None] * 1e4)
        ext = ".csv.gz" if kind == "full" else ".csv"
        write("expt1_%s_raw_counts_%s%s%s" % (kind, name, SUF, ext), R, rows, labs, "%d"); write("expt1_%s_normalized_%s%s%s" % (kind, name, SUF, ext), Nn, rows, labs, "%.6g")
    print("%-24s %d cells written" % (name, len(labs)), flush=True)
open("README_for_expt1_tables%s.txt" % SUF, "w").write("""Per-cell tables, scRNA-seq experiment 1 (HAP1, 6 h post infection), same layout as the experiment 3 tables.

Conditions (one file each; replicates A-C together): PV-UnaG MOI 1 and PV-WT MOI 1, each with GuHCl and with hydantoin (every experiment 1
sample carries one of the two inhibitors), plus mock + GuHCl and mock + hydantoin for reference.
Cells: total molecules < 70,000 and mitochondrial reads < {MT}%%, as in the experiment 1 analysis. Cells per condition: cells_per_condition.csv.
Columns: one per cell, labelled "<sample> <cell barcode>".
full (.csv.gz): all 18,902 protein-coding genes, then PV_genome (viral RNA) as the last row.
slim (.csv): the %d protein-coding genes averaging at least 1 molecule per cell across these cells, most to least expressed, then
PV_genome (viral RNA). Gene list with averages: expt1_slim_gene_list.csv.
raw_counts: molecules (UMIs) per gene per cell. normalized: each cell's counts divided by its total molecules, x 10,000, then
log(1 + x) (natural log), the standard Seurat/scanpy normalization.
""".replace("{MT}", "%g" % MT_MAX) % len(slim))
