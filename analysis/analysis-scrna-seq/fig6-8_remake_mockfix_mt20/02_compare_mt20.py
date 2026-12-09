#!/usr/bin/env python3
""": what the 20% run changes in the Figs 7-9 tests. 2026-12-06. Reads check10/ (= the reference run's files, byte for byte) and
mt20/ tests_old_vs_new.csv; the figures use the *_new columns (6 h against the matched Expt 1 mock). Writes star_changes_mt20.csv.
  /opt/homebrew/bin/python3 -I 02_compare_mt20.py | tee 02_compare_mt20.out.txt
"""
import csv, os
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
load = lambda run: {(r["family"], r["gene"], r["comparison"]): r for r in csv.DictReader(open(os.path.join(HERE, run, "tests_old_vs_new.csv")))}
A, B = load("check10"), load("mt20")
assert list(A) == list(B)
rows, n = [], Counter()
for k in A:
    a, b = A[k], B[k]
    n[(k[0], k[2], "tested 10%")] += a["status_new"] == "tested"
    n[(k[0], k[2], "tested 20%")] += b["status_new"] == "tested"
    n[(k[0], k[2], "star 10%")] += a["sig_new"] == "1"
    n[(k[0], k[2], "star 20%")] += b["sig_new"] == "1"
    if a["sig_new"] != b["sig_new"] or a["status_new"] != b["status_new"]:
        rows.append({"family": k[0], "gene": k[1], "comparison": k[2], "status_10": a["status_new"], "status_20": b["status_new"],
                     "q_10": a["q_new"], "q_20": b["q_new"], "star_10": a["sig_new"], "star_20": b["sig_new"]})
with open(os.path.join(HERE, "star_changes_mt20.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]) if rows else ["family"]); w.writeheader(); w.writerows(rows)
print("family   comparison     tested 10% -> 20%   stars (q < 0.05) 10% -> 20%   stars gained / lost")
for f in ("target", "catalog"):
    for c in dict.fromkeys(k[2] for k in A if k[0] == f):
        g = sum(1 for r in rows if r["family"] == f and r["comparison"] == c and r["star_20"] == "1" and r["star_10"] == "0")
        l = sum(1 for r in rows if r["family"] == f and r["comparison"] == c and r["star_20"] == "0" and r["star_10"] == "1")
        print("%-8s %-14s %6d -> %-6d       %6d -> %-6d               %d / %d" % (f, c, n[(f, c, "tested 10%")], n[(f, c, "tested 20%")],
              n[(f, c, "star 10%")], n[(f, c, "star 20%")], g, l))
print("wrote star_changes_mt20.csv (%d rows: a star or the tested status changes)" % len(rows))
