#!/usr/bin/env python3
"""Fig 7 qualifier screen. Usage: python3 04_fig7_screen.py <Metabolic Gene_Set_Membership.csv>
 under the re-referenced 6 h test.
collaborator's rule: a gene from the 155-gene lipid candidate pool is shown if increased (mean log2 difference > 0) at catalog
q < 0.05 in any displayed comparison (60, 60+60, 6 h). The pool CSV is not on disk, so the screen runs on a superset:
every catalog gene in collaborator's lipid modules L01-L11 and T07-T12, the five lipid regulators of, and the
phosphoinositide block of the catalog (PIK3CA onward). Old rule run first as a check: it must return collaborator's 24."""
import importlib.util, csv, collections, re, sys, numpy as np, pandas as pd, openpyxl, warnings
warnings.filterwarnings("ignore")
import os
INP = next(p for p in ("../inputs", "../fig678/inputs") if os.path.isdir(p))   # device layout, then workspace layout
spec = importlib.util.spec_from_file_location("r", "02_reproduce_tests.py"); r = importlib.util.module_from_spec(spec); spec.loader.exec_module(r)
wb = openpyxl.load_workbook(os.path.join(INP, "Figure 6-8 source data.xlsx"), read_only=True)
cat = list(dict.fromkeys(x[1] for x in list(wb["Late AB sensitivity"].iter_rows(values_only=True))[5:] if x[0] == "catalog"))
sets = collections.defaultdict(list)
for m in csv.DictReader(open(sys.argv[1])): sets[m["gene_set"]].append(m["gene"])
mod = {}
for s, gs in sets.items():
    if re.match(r"(L\d\d|T0[7-9]|T1[0-2]) ", s):
        for g in gs: mod.setdefault(g, s)
for g in ["INSIG1", "MLXIPL", "SCAP", "SREBF1", "SREBF2"]: mod.setdefault(g, "R01 lipid regulators")
for g in cat[cat.index("PIK3CA"):]: mod.setdefault(g, "PI block (catalog)")
pool = [g for g in cat if g in mod]
ORIG = "SCD GPAM LPIN1 ETNK1 ETNK2 EBP FDPS HMGCR HSD17B7 IDI1 MVD MVK DEGS1 SPTLC1 PGS1 CERT1 CDC50A INSIG1 PIK3CA PI4K2A PI4KA INPP5E OCRL PIP4P1".split()
DROP = "ETNK1 ETNK2 EBP MVK DEGS1 PI4K2A INPP5E OCRL PIP4P1".split()
t = pd.read_csv("tests_old_vs_new.csv"); t = t[t.family == "catalog"].set_index(["gene", "comparison"])
def eff(g, case, ctrl):
    i = r.row(g); return None if i is None else float(r.vals(i, case)[1].mean() - r.vals(i, ctrl)[1].mean())
OLDC = {"60": ("60", "mock"), "60+60": ("60+60", "mock"), "6 h": ("6h_s1", "mock")}
NEWC = {"60": ("60", "mock"), "60+60": ("60+60", "mock"), "6 h": ("6h_s1", "e1mock")}
def hits(g, col, C):
    out = []
    for lab, (case, ctrl) in C.items():
        try: q = t.loc[(g, lab), col]
        except KeyError: continue
        e = eff(g, case, ctrl)
        if pd.notna(q) and q < 0.05 and e is not None and e > 0: out.append(f"{lab} (q {q:.3g}, {e:+.2f})")
    return out
old = {g: hits(g, "q_old", OLDC) for g in pool}; new = {g: hits(g, "q_new", NEWC) for g in pool}
oldq = [g for g in pool if old[g]]
print("superset size", len(pool), "| old rule returns", len(oldq), "| equals co-author's 24:", set(oldq) == set(ORIG))
print("  old extras (not among co-author's 24; FABP7 = all-zero Expt 3, sparse display suppressed):", sorted(set(oldq) - set(ORIG)), "| originals missed:", sorted(set(ORIG) - set(oldq)))
newq = [g for g in pool if new[g]]
print("new rule returns", len(newq))
print("  originals lost:", [g for g in ORIG if g not in newq], "== the 9:", sorted(g for g in ORIG if g not in newq) == sorted(DROP))
add = [g for g in newq if g not in ORIG]
print("  new qualifiers:", len(add))
with open("fig7_new_qualifiers.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["gene", "set", "qualifying comparisons (q, log2 difference)", "old qualifying comparisons"])
    for g in add: w.writerow([g, mod[g], "; ".join(new[g]), "; ".join(old[g])]); print("   ", g, "|", mod[g], "|", "; ".join(new[g]))
