""": how the bulk RNA-seq figure's values come from the counts collaborator already has, checked, and a workbook that shows it.

Figure 5 (bulk RNA-seq FOS and EGR1 time courses) and Figure S6 (expanded bulk) are drawn by
figure work/bulk RNA-seq/data/fig04_options.py --set final, which plots log2(CPM + 1) from the provider's CPM matrix and
asserts it equals data/fig04_bulk_values.csv (written by fig04_bulk.py). This script:
  1. checks that the counts and library sizes in the 27 Oct shared-folder package are the files the figure reads (md5);
  2. finds the CPM denominator: the provider's CPM = count / library_size_all_genes x 1e6 (not the kept-gene total);
  3. runs fig5_values_from_counts.py on the package copy and asserts it reproduces fig04_bulk_values.csv;
  4. sizes the three things that could bend the curves: the +1, viral reads in the denominator (run 1 only), and
     library-size scaling against DESeq2's median-of-ratios size factors;
  5. writes the workbook for collaborator (live Excel formulas with cached values) and reads it back.
Libraries: the manuscript's 80, batch JXW36Q (22; "sequencing run 1") and QL68PM 1-58 ("run 2"). No random steps.
  python3 01_check_and_workbook.py | tee 01_check_and_workbook.out.txt
"""
import hashlib
import os
import subprocess
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
MS = os.path.expanduser("~/Desktop/cameron lab/manuscript 2026")
PROV = os.path.join(MS, "to Craig/20261027 shared folder/for Craig 20261027 (shared folder)",
                    "bulk RNA-seq, Plasmidsaurus (raw counts, all 4 orders)")
CRAIG = os.path.join(PROV, "combined - the manuscript's 80 samples")
PKG = os.path.expanduser("~/Desktop/claude-bulk-rna-seq/BARC_review_package_2/data")
FIG = os.path.join(MS, "figure work/bulk RNA-seq/data")
M = "final bulk rnaseq expt combined counts matrix"
PANEL = ["FOS", "FOSB", "JUN", "JUNB", "EGR1", "EGR2", "EGR3", "IER2", "KLF2", "KLF6", "ATF3", "CCN1"]
OUT = "Figure 5 bulk values from counts.xlsx"


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


# ---- 1. the package's files are the figure's files
for a, b in ((os.path.join(CRAIG, M + ".csv"), os.path.join(PKG, "counts", M + ".csv")),
             (os.path.join(CRAIG, M + " - library sizes.csv"), os.path.join(PKG, "design", M + " - library sizes.csv"))):
    assert md5(a) == md5(b), (a, b)
    print("same file as the figure reads: %s  md5 %s" % (os.path.basename(a), md5(a)))

counts = pd.read_csv(os.path.join(CRAIG, M + ".csv"), low_memory=False)
lib = pd.read_csv(os.path.join(CRAIG, M + " - library sizes.csv")).set_index("sample")
cpm = pd.read_csv(os.path.join(PKG, "counts", "final bulk rnaseq expt combined expression matrix.csv"), low_memory=False)
cpm.columns = [c.replace("﻿", "") for c in cpm.columns]
meta = pd.read_csv(os.path.join(PKG, "design", "sample_metadata.csv")).set_index("sample_id")
S = list(lib.index)
assert len(S) == 80 and set(S) == set(meta.index) and (counts.gene_id.values == cpm.gene_id.values).all()
print("libraries: %d JXW36Q (run 1), %d QL68PM (run 2, indices %d-%d)" % (
    (lib.batch == "JXW36Q").sum(), (lib.batch == "QL68PM").sum(),
    lib.provider_index[lib.batch == "QL68PM"].min(), lib.provider_index[lib.batch == "QL68PM"].max()))

# ---- 2. the CPM denominator
C, P = counts[S].astype(float), cpm[S].astype(float)
for k in ("library_size_all_genes", "library_size_kept_genes"):
    d = (C / lib[k] * 1e6 - P).abs()
    print("provider CPM vs count / %s x 1e6: max |diff| %.4g CPM, max relative (CPM > 1) %.3g"
          % (k, d.max().max(), (d / P.where(P > 1)).max().max()))
d = (C / lib.library_size_all_genes * 1e6 - P).abs()
assert d.max().max() < 0.01 and (d / P.where(P > 1)).max().max() < 1e-6
print("=> CPM = count / library_size_all_genes x 1e6, all %d genes x 80 libraries" % len(C))

# ---- 3. the standalone script reproduces the figure's values
subprocess.run([sys.executable, os.path.join(HERE, "fig5_values_from_counts.py"), CRAIG], cwd=HERE, check=True)
mine = pd.read_csv(os.path.join(HERE, "fig5_values_from_counts.csv"))
fig = pd.read_csv(os.path.join(FIG, "fig04_bulk_values.csv"))
j = fig.merge(mine, on=["library", "gene"], how="outer", indicator=True)
assert len(j) == len(fig) == 960 and (j._merge == "both").all()
dv = (j.log2_CPM_plus_1_x - j.log2_CPM_plus_1_y).abs().max()
assert dv < 5.1e-5, dv
print("fig5_values_from_counts.py reproduces fig04_bulk_values.csv: 960 values (12 genes x 80), max |diff| %.1e "
      "(that file is rounded to 4 dp)" % dv)
base = {g: mine[mine.library.isin(meta.index[meta.condition == "untreated_" + g])].groupby("gene").log2_CPM_plus_1.mean()
        for g in ("WT", "KO")}
j["fc"] = [r.log2_CPM_plus_1_y - base[r.genotype_of_cells][r.gene] for r in j.itertuples()]
dfc = (j.fc - j.log2FC_vs_untreated_same_genotype).abs().max()
assert dfc < 1e-4, dfc
print("heatmap value (log2(CPM + 1) minus the mean of the two untreated libraries of the same cells) reproduces "
      "log2FC_vs_untreated_same_genotype: max |diff| %.1e" % dfc)

# which libraries each figure draws (fig04_options.py: drawn('full', t0) and LEFT_OUT; the full layout's six panels)
fig5_conds = ["infection_WT_noserum", "infection_KO_noserum", "supe_WTinfxn_to_WT", "supe_WTinfxn_to_KO",
              "supe_WTBiCis_to_WT", "supe_WTRLuc_to_WT", "supe_WTpMO_to_WT", "supe_WTBiCis_to_KO", "supe_WTpRLuc_to_KO",
              "untreated_WT", "untreated_KO", "infection_WT_plusserum"]
shown = set(fig.library[fig.shown_in_figure])
tp = pd.to_numeric(meta.timepoint, errors="coerce")
in_s6_tc = [s for s in S if s in shown and meta.loc[s, "condition"] in fig5_conds]
in_fig5 = [s for s in in_s6_tc if tp[s] != 0]
print("drawn: Figure 5 time courses %d libraries (no 0 min); Figure S6 heatmap %d, its time courses %d"
      % (len(in_fig5), len(shown), len(in_s6_tc)))

# ---- 4. what could bend the curves
f5 = mine[mine.library.isin(in_fig5) & mine.gene.isin(["FOS", "EGR1"])]
lo = f5.CPM.min()
print("the +1: lowest FOS/EGR1 CPM drawn in Figure 5 is %.1f (log2(CPM + 1) %.2f); log2(CPM + 1) - log2(CPM) there "
      "is %.2f, and %.3f at the median (%.0f CPM)" % (lo, np.log2(lo + 1), np.log2(lo + 1) - np.log2(lo),
                                                   np.log2(f5.CPM.median() + 1) - np.log2(f5.CPM.median()), f5.CPM.median()))
jx = pd.read_csv(os.path.join(PROV, "JXW36Q (2026-04 batch 1 - manuscript)", "JXW36Q-expression-matrix.tsv"), sep="\t",
                 low_memory=False)
pv = jx[jx.gene_id.astype(str) == "197166"]
assert len(pv) == 1 and pv.gene_name.iloc[0] == "gi|61252|emb|V01149.1|"
vir = pd.Series({s: float(pv["JXW36Q_%d_count" % lib.loc[s, "provider_index"]].iloc[0]) / lib.loc[s, "library_size_all_genes"]
                 for s in S if lib.loc[s, "batch"] == "JXW36Q"})
print("viral reads in the denominator (run 1 only; the run-2 reference has no PV genome): %.2f-%.2f%% of a run-1 library; "
      "host log2(CPM + 1) lower by at most %.3f" % (100 * vir.min(), 100 * vir.max(), -np.log2(1 - vir.max())))
pos = C[(C > 0).all(axis=1)]
lg = np.log(pos)
sf = np.exp((lg.sub(lg.mean(axis=1), axis=0)).median())          # DESeq2 median-of-ratios, on the 80 libraries
ls = lib.library_size_all_genes / np.exp(np.log(lib.library_size_all_genes).mean())
shift = np.log2(sf / ls)                                          # >0: DESeq2 would put this library lower than CPM does
shift -= shift.mean()
print("size factors (median of ratios, %d genes with a count in all 80) vs library size: log2 ratio per library, "
      "centred, %.2f to %.2f over all 80; %.2f to %.2f over Figure 5's %d" % (len(pos), shift.min(), shift.max(),
                                                                       shift[in_fig5].min(), shift[in_fig5].max(),
                                                                       len(in_fig5)))
print("  by run: JXW36Q mean %+.3f, QL68PM mean %+.3f" % (shift[lib.batch == "JXW36Q"].mean(),
                                                         shift[lib.batch == "QL68PM"].mean()))
line = pd.Series({s: (meta.loc[s, "condition"], s[-1] if s[-1] in "bc" else "") for s in in_fig5
                 if not meta.loc[s, "condition"].startswith("untreated")})
spread = shift[line.index].groupby(line).agg(lambda v: v.max() - v.min())
run_gap = shift[lib.batch == "JXW36Q"].mean() - shift[lib.batch == "QL68PM"].mean()
print("  within one Figure 5 line (%d lines): the points move apart or together by at most %.2f log2 (median %.2f); "
      "run 1 against run 2, on average %.2f" % (len(spread), spread.max(), spread.median(), -run_gap))

# ---- 5. the workbook
import xlsxwriter  # noqa: E402

RUN = {"JXW36Q": "run 1 (JXW36Q)", "QL68PM": "run 2 (QL68PM)"}
cells = {s: ("PVR KO" if g == "KO" else "WT") for s, g in fig.drop_duplicates("library").set_index("library").genotype_of_cells.items()}
order = sorted(S, key=lambda s: (cells[s] != "WT", meta.loc[s, "condition"], s[-1] if s[-1] in "bc" else "",
                                 -1 if pd.isna(tp[s]) else tp[s], s))

readme = [
    "How the bulk RNA-seq figure's values are made from the counts. 27 October 2026.",
    "",
    "Figures: 'Figure 5 - bulk RNA-seq FOS and EGR1 time courses' and 'Figure S6 - expanded bulk RNA-seq'.",
    "Input: the counts matrix and library sizes already sent (shared folder, 'combined - the manuscript's 80 samples').",
    "80 libraries from two sequencing runs: run 1 (JXW36Q, 22 libraries) and run 2 (QL68PM, 58).",
    "",
    "One value per gene per library, in three steps:",
    "  1. count: reads the provider's featureCounts assigned to the gene (a read that maps to several genes is",
    "     split between them, so some counts are fractional).",
    "  2. CPM = count / library size x 1,000,000. Library size = all reads assigned to any gene in that library",
    "     (the 'library_size_all_genes' column). This is the provider's own CPM, unchanged.",
    "  3. plotted value = log2(CPM + 1). The +1 keeps zero counts on the axis.",
    "The heatmap in Figure S6 only: the plotted value minus the mean of the two untreated libraries of the same cells",
    "(for a supernatant, the cells that received it). 0 = untreated level; +1 = twice untreated.",
    "",
    "Nothing else is applied: no housekeeping gene, no reference sample, no DESeq2 or TMM size factors, no scaling",
    "between the two runs, no batch correction. The x 1,000,000 in step 2 is the only multiplication.",
    "To go back from the axis: CPM = 2^value - 1; reads = CPM x library size / 1,000,000.",
    "",
    "Sheets:",
    "  FOS and EGR1, step by step: every library, with the count, library size and each step as an Excel formula.",
    "  all 12 genes: the same for the heatmap's 12 genes, and the heatmap value.",
    "  untreated reference: the mean of the two untreated libraries, per gene and cells.",
    "  normalization check: each library's size, and how far DESeq2-style size factors would move it.",
    "",
    "Checks:",
    "  - The counts and library sizes sent are byte-identical to the files the figure script reads.",
    "  - Step 2 reproduces the provider's CPM for all 42,852 genes in all 80 libraries (largest difference",
    "    %.4f CPM). Dividing by the kept-gene total instead would be off by up to 5.5%%." % d.max().max(),
    "  - fig5_values_from_counts.py, run on the files sent, gives the figure's 960 values (12 genes x 80 libraries)",
    "    to the 4 decimals of fig04_bulk_values.csv.",
    "",
    "Things that could bend the curves, sized:",
    "  - The +1: at the lowest FOS or EGR1 value in Figure 5 (%.1f CPM) it adds %.2f to the log2 value; at the" % (
        lo, np.log2(lo + 1) - np.log2(lo)),
    "    median (%.0f CPM), %.3f." % (f5.CPM.median(), np.log2(f5.CPM.median() + 1) - np.log2(f5.CPM.median())),
    "  - Viral reads: run 1's reference included the poliovirus genome, so its library sizes count viral reads",
    "    (%.2f-%.2f%% of a library); run 2's did not. Host values in run 1 sit at most %.3f log2 lower for it." % (
        100 * vir.min(), 100 * vir.max(), -np.log2(1 - vir.max())),
    "  - Library-size scaling vs DESeq2's size factors: switching would move each library's whole set of values",
    "    by %.2f to %.2f log2 (%.2f to %.2f for the libraries in Figure 5). Within one Figure 5 line the points" % (
        shift.min(), shift.max(), shift[in_fig5].min(), shift[in_fig5].max()),
    "    would move apart or together by at most %.2f log2 (median %.2f); the axes span about 8 log2 units." % (
        spread.max(), spread.median()),
    "    Run 1 libraries as a group would rise %.2f log2 relative to run 2." % -run_gap,
    "  - Runs: no line joins libraries from the two runs (filled markers = run 1, open = run 2). The values are",
    "    not corrected between runs, so a run-1 line against a run-2 line includes any difference between runs.",
    "",
    "Files here:",
    "  fig5_values_from_counts.py: steps 1-3 from the files sent (python fig5_values_from_counts.py \"<combined folder>\").",
    "  fig04_bulk_values.csv: the figure's own values file, as the figure script wrote it.",
    "  fig04_bulk.py, fig04_options.py: the figure scripts (they read our copies of the same files, so they will not",
    "    run elsewhere unchanged; fig04_options.py --set final draws Figures 5 and S6).",
]

with open(os.path.join(HERE, "README for Craig.txt"), "w") as fh:
    fh.write("\n".join(readme) + "\n")
wb = xlsxwriter.Workbook(os.path.join(HERE, OUT))
B = wb.add_format({"bold": True, "text_wrap": True, "valign": "top"})
N0, N1, N2, N4 = (wb.add_format({"num_format": f}) for f in ("#,##0", "#,##0.0", "0.00", "0.0000"))
ws = wb.add_worksheet("README")
ws.set_column(0, 0, 118)
for i, line in enumerate(readme):
    ws.write_string(i, 0, line, B if i == 0 else None)

lib_row = {}
ws = wb.add_worksheet("FOS and EGR1, step by step")
hdr = ["library", "cells", "condition", "time (min)", "sequencing run", "in Figure 5", "in Figure S6",
       "library size (all genes)", "FOS count", "FOS CPM", "FOS log2(CPM + 1)", "EGR1 count", "EGR1 CPM",
       "EGR1 log2(CPM + 1)"]
ws.write_row(0, 0, hdr, B)
gi = mine.set_index(["gene", "library"])
for r, s in enumerate(order, start=1):
    lib_row[s] = r
    x = r + 1
    t = tp.get(s)
    ws.write_row(r, 0, [s, cells[s], meta.loc[s, "condition"]])
    ws.write(r, 3, "untreated" if pd.isna(t) else int(t))
    ws.write_row(r, 4, [RUN[lib.loc[s, "batch"]], "yes" if s in in_fig5 else "", "yes" if s in shown else ""])
    ws.write_number(r, 7, lib.loc[s, "library_size_all_genes"], N0)
    for k, g in enumerate(("FOS", "EGR1")):
        c0 = 8 + 3 * k
        v = gi.loc[(g, s)]
        cl, cc = xlsxwriter.utility.xl_col_to_name(c0), xlsxwriter.utility.xl_col_to_name(c0 + 1)
        ws.write_number(r, c0, v["count"], N1)
        ws.write_formula(r, c0 + 1, "=%s%d/$H%d*1000000" % (cl, x, x), N1, v.CPM)
        ws.write_formula(r, c0 + 2, "=LOG(%s%d+1,2)" % (cc, x), N4, v.log2_CPM_plus_1)
ws.freeze_panes(1, 1)
ws.set_column(0, 0, 34)
ws.set_column(1, 1, 7)
ws.set_column(2, 2, 24)
ws.set_column(3, 6, 12)
ws.set_column(7, 13, 13)
ws.autofilter(0, 0, len(order), len(hdr) - 1)

ws2 = wb.add_worksheet("untreated reference")
ws2.write_row(0, 0, ["cells", "gene", "untreated a", "untreated b", "mean log2(CPM + 1)"], B)
ref_cell, r = {}, 1
for g, nm in (("WT", "WT"), ("KO", "PVR KO")):
    ua, ub = sorted(meta.index[meta.condition == "untreated_" + g])
    for gene in PANEL:
        a, b = gi.loc[(gene, ua)].log2_CPM_plus_1, gi.loc[(gene, ub)].log2_CPM_plus_1
        ws2.write_row(r, 0, [nm, gene])
        ws2.write_number(r, 2, a, N4)
        ws2.write_number(r, 3, b, N4)
        ws2.write_formula(r, 4, "=AVERAGE(C%d:D%d)" % (r + 1, r + 1), N4, (a + b) / 2)
        ref_cell[(nm, gene)] = "'untreated reference'!$E$%d" % (r + 1)
        r += 1
ws2.write_string(r + 1, 0, "Untreated libraries: WT %s; PVR KO %s." % (
    ", ".join(sorted(meta.index[meta.condition == "untreated_WT"])), ", ".join(sorted(meta.index[meta.condition == "untreated_KO"]))))
ws2.set_column(0, 4, 18)

ws3 = wb.add_worksheet("all 12 genes")
hdr3 = ["library", "cells", "condition", "time (min)", "sequencing run", "in Figure S6 heatmap", "gene", "count",
        "library size (all genes)", "CPM", "log2(CPM + 1)", "heatmap value (minus untreated)"]
ws3.write_row(0, 0, hdr3, B)
r = 1
for s in order:
    t = tp.get(s)
    for gene in PANEL:
        v, x = gi.loc[(gene, s)], r + 1
        ws3.write_row(r, 0, [s, cells[s], meta.loc[s, "condition"]])
        ws3.write(r, 3, "untreated" if pd.isna(t) else int(t))
        ws3.write_row(r, 4, [RUN[lib.loc[s, "batch"]], "yes" if s in shown else "", gene])
        ws3.write_number(r, 7, v["count"], N1)
        ws3.write_number(r, 8, lib.loc[s, "library_size_all_genes"], N0)
        ws3.write_formula(r, 9, "=H%d/I%d*1000000" % (x, x), N1, v.CPM)
        ws3.write_formula(r, 10, "=LOG(J%d+1,2)" % x, N4, v.log2_CPM_plus_1)
        refv = base["KO" if cells[s] == "PVR KO" else "WT"][gene]
        ws3.write_formula(r, 11, "=K%d-%s" % (x, ref_cell[(cells[s], gene)]), N4, v.log2_CPM_plus_1 - refv)
        r += 1
ws3.freeze_panes(1, 1)
ws3.set_column(0, 0, 34)
ws3.set_column(2, 2, 24)
ws3.set_column(3, 11, 13)
ws3.autofilter(0, 0, r - 1, len(hdr3) - 1)

ws4 = wb.add_worksheet("normalization check")
ws4.write_row(0, 0, ["library", "sequencing run", "in Figure 5", "library size (all genes)",
                     "library size / geometric mean", "DESeq2 size factor", "log2(size factor / scaled library size), centred",
                     "viral reads, % of library (run 1 only)"], B)
for r, s in enumerate(order, start=1):
    ws4.write_row(r, 0, [s, RUN[lib.loc[s, "batch"]], "yes" if s in in_fig5 else ""])
    ws4.write_number(r, 3, lib.loc[s, "library_size_all_genes"], N0)
    ws4.write_number(r, 4, ls[s], N4)
    ws4.write_number(r, 5, sf[s], N4)
    ws4.write_number(r, 6, shift[s], N2)
    if s in vir.index:
        ws4.write_number(r, 7, 100 * vir[s], N2)
ws4.write_string(len(order) + 2, 0, "Size factors: DESeq2's median-of-ratios, computed on the %d genes with a count in all 80 "
                 "libraries. A positive value means DESeq2 would place that library's values lower than CPM does, by that "
                 "many log2 units." % len(pos))
ws4.set_column(0, 0, 34)
ws4.set_column(1, 7, 16)
wb.close()

# read back: cached values equal the computed ones
import openpyxl  # noqa: E402

x = openpyxl.load_workbook(os.path.join(HERE, OUT), data_only=True)
st = x["FOS and EGR1, step by step"]
rows = list(st.iter_rows(min_row=2, values_only=True))
assert len(rows) == 80
for row in rows:
    for k, g in enumerate(("FOS", "EGR1")):
        assert abs(row[10 + 3 * k] - gi.loc[(g, row[0])].log2_CPM_plus_1) < 1e-12
rb = pd.DataFrame(list(x["all 12 genes"].iter_rows(min_row=2, values_only=True)), columns=hdr3)
chk = rb.merge(fig, left_on=["library", "gene"], right_on=["library", "gene"])
assert len(rb) == len(chk) == 960
assert (chk["log2(CPM + 1)"] - chk.log2_CPM_plus_1).abs().max() < 5.1e-5
assert (chk["heatmap value (minus untreated)"] - chk.log2FC_vs_untreated_same_genotype).abs().max() < 1e-4
assert sum(r[5] == "yes" for r in rows) == len(in_fig5) and sum(r[6] == "yes" for r in rows) == 76
f = openpyxl.load_workbook(os.path.join(HERE, OUT))["FOS and EGR1, step by step"]
print("workbook: %s; read back, its cached values equal the figure's values; formulas e.g. %s, %s"
      % (OUT, f["J2"].value, f["K2"].value))
