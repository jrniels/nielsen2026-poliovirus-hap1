#!/usr/bin/env python3
""": Fig 7 A's Expt 1 per-cell inputs at < 20% mtRNA. 2026-12-06.
build_fig6.py (today's Fig 7) reads, for panel A, inputs/expt1_6h_stock1_hydantoin_IEG_lognorm.csv and
inputs/expt1_mock_hydantoin_IEG_lognorm.csv: the FOS, JUN, EGR1 and IER2 rows of the 10-25 normalized tables
(../expt1_per_cell_tables_20261025/expt1_full_normalized_{PV-UnaG_MOI1_hydantoin,mock_hydantoin}.csv.gz), lines copied as written.
This copies the same lines from the 10% tables into check10/ and from the _mt20 tables into mt20/.
Check: check10/ the co-author's two files equal the reference run's inputs byte for byte.
  /opt/homebrew/bin/python3 -I 04_fig7a_ieg_mt20.py | tee 04_fig7a_ieg_mt20.out.txt
"""
import gzip, hashlib, os

HERE = os.path.dirname(os.path.abspath(__file__))
E1 = os.path.join(HERE, "..", "expt1_per_cell_tables_20261025")
md5 = lambda f: hashlib.md5(open(f, "rb").read()).hexdigest()
for out, src in (("expt1_6h_stock1_hydantoin_IEG_lognorm.csv", "expt1_full_normalized_PV-UnaG_MOI1_hydantoin%s.csv.gz"),
                 ("expt1_mock_hydantoin_IEG_lognorm.csv", "expt1_full_normalized_mock_hydantoin%s.csv.gz")):
    ref = open(os.path.join(HERE, "inputs", out), "rb").read()
    order = [l.split(b",", 1)[0] for l in ref.splitlines(keepends=True)[1:]]
    for run, suf in (("check10", ""), ("mt20", "_mt20")):
        lines = {}
        with gzip.open(os.path.join(E1, src % suf), "rb") as fh:
            head = fh.readline()
            for l in fh:
                g = l.split(b",", 1)[0]
                if g in order:
                    assert g not in lines; lines[g] = l
        body = head + b"".join(lines[g] for g in order)
        p = os.path.join(HERE, run, out)
        with open(p, "wb") as fh:
            fh.write(body)
        assert os.path.getsize(p) == len(body)
        cells = head.count(b",")
        print("%-8s %-45s %d genes %s, %d cells, md5 %s" % (run, out, len(order), b" ".join(order).decode(), cells, md5(p)[:12]))
        if run == "check10":
            assert body == ref, "check10 differs from the reference run's input"
            print("         equals the reference run's inputs/%s byte for byte" % out)
