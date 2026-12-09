#!/usr/bin/env python3
""": star changes in the cells Figs 8 and 9 show, 10% -> 20%. 2026-12-06.
Fig 8 (build_fig7.py) B rows: collaborator's lipid rule (increased at catalog q < 0.05 in 60, 60+60 or 6 h), from 04_fig7_screen.py
run in check10/ and mt20/. Fig 9 (build_fig8.py): the 94 genes of sheet 'F8 response genes', catalog family, 60 / 60+60 / 6 h.
A star = status_new 'tested' and q_new < 0.05, as the builders draw it. Writes figure_cells_mt20.csv.
  ~/Library/jupyterlab-desktop/jlab_server/bin/python3 -I 03_figure_cells_mt20.py | tee 03_figure_cells_mt20.out.txt
"""
import csv, hashlib, os, openpyxl

HERE = os.path.dirname(os.path.abspath(__file__))
P = lambda *a: os.path.join(HERE, *a)
md5 = lambda f: hashlib.md5(open(f, "rb").read()).hexdigest()
assert md5(P("inputs", "Figure 6-8 source data.xlsx")) == "dd3cb63198d398c74c8b241f9992f04f"
assert md5(P("check10", "tests_old_vs_new.csv")) == md5(P("inputs", "tests_old_vs_new.csv")) == "170680bf5568b4804d36c823520b503d"
assert md5(P("check10", "fig7_new_qualifiers.csv")) == md5(P("inputs", "fig7_new_qualifiers.csv"))

ws = openpyxl.load_workbook(P("inputs", "Figure 6-8 source data.xlsx"), data_only=True, read_only=True)["F8 response genes"]
rows = list(ws.iter_rows(values_only=True)); h = next(i for i, r in enumerate(rows) if r[0] == "Gene")
F9 = [r[0] for r in rows[h + 1:] if r[0] is not None]
assert len(F9) == 94 and len(set(F9)) == 94          # build_fig8.py asserts 94 rows

ORIG = "SCD GPAM LPIN1 ETNK1 ETNK2 EBP FDPS HMGCR HSD17B7 IDI1 MVD MVK DEGS1 SPTLC1 PGS1 CERT1 CDC50A INSIG1 PIK3CA PI4K2A PI4KA INPP5E OCRL PIP4P1".split()
DROP = "ETNK1 ETNK2 EBP MVK DEGS1 PI4K2A INPP5E OCRL PIP4P1".split()   # build_fig7.py
def tests(run):
    t = {}
    for r in csv.DictReader(open(P(run, "tests_old_vs_new.csv"))):
        if r["family"] == "catalog" and r["comparison"] in ("60", "60+60", "6 h"):
            assert (r["gene"], r["comparison"]) not in t
            t[(r["gene"], r["comparison"])] = r["status_new"] == "tested" and float(r["q_new"]) < 0.05
    return t
def lipid_rows(run):   # the rows 04_fig7_screen.py's new rule returns: collaborator's 24 that still qualify, then its new qualifiers
    out = open(P(run, "04_fig7_screen.out.txt")).read()
    lost = eval(out.split("originals lost: ")[1].split(" ==")[0])
    new = [r["gene"] for r in csv.DictReader(open(P(run, "fig7_new_qualifiers.csv")))]
    return [g for g in ORIG if g not in lost] + new
T = {"10": tests("check10"), "20": tests("mt20")}
L = {"10": lipid_rows("check10"), "20": lipid_rows("mt20")}
assert L["10"] == [g for g in ORIG if g not in DROP] + [r["gene"] for r in csv.DictReader(open(P("inputs", "fig7_new_qualifiers.csv")))]
assert len(L["10"]) == 25

out = []
print("Fig 8 B (lipid heatmap) rows: %d at 10%%, %d at 20%%" % (len(L["10"]), len(L["20"])))
print("  leave at 20%:", [g for g in L["10"] if g not in L["20"]], "| join at 20%:", [g for g in L["20"] if g not in L["10"]])
for g in dict.fromkeys(L["10"] + L["20"]):
    out.append({"figure": "8 B", "gene": g, "comparison": "row", "at_10": int(g in L["10"]), "at_20": int(g in L["20"])})
for fig, genes in (("8 B", [g for g in L["10"] if g in L["20"]]), ("9", F9)):
    gain, lose = [], []
    for g in genes:
        for c in ("60", "60+60", "6 h"):
            a, b = T["10"].get((g, c), False), T["20"].get((g, c), False)
            if a != b:
                (gain if b else lose).append("%s %s" % (g, c))
                out.append({"figure": fig, "gene": g, "comparison": c, "at_10": int(a), "at_20": int(b)})
    n10 = sum(T["10"].get((g, c), False) for g in genes for c in ("60", "60+60", "6 h"))
    n20 = sum(T["20"].get((g, c), False) for g in genes for c in ("60", "60+60", "6 h"))
    print("Fig %s stars on rows kept at both thresholds: %d -> %d | gained %s | lost %s" % (fig, n10, n20, gain, lose))
with open(P("figure_cells_mt20.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["figure", "gene", "comparison", "at_10", "at_20"]); w.writeheader(); w.writerows(out)
print("wrote figure_cells_mt20.csv (%d rows; comparison 'row' = whether the gene is a Fig 8 B row)" % len(out))
