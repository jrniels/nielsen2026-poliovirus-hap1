#!/usr/bin/env python3
""" step 5 (brief item 6): collaborator counts 1,878 genes up at 60 min and 1,353 up at both later times; Figure 5 data.xlsx gives
1,867 and 1,348. His appendix PDF encodes interval by colour, so its three lists are read from the PDF's text colours
(pdftohtml -xml) and compared gene by gene with ours, after his page-47 symbol map (RNA-seq symbol -> current HGNC symbol).
  ~/Library/jupyterlab-desktop/jlab_server/bin/python3 -I -W ignore 05_appendix_counts.py | tee 05_appendix_counts.out.txt
"""
import re, subprocess, tempfile, collections, os
import numpy as np, pandas as pd

MS = "./"
PDF = MS + "from Craig and Mohamad/Table_X_and_Fig_X 20261201/Appendix for thesis_Nielsen_Induced_Host_Gene_Lists_Complete.pdf"
with tempfile.TemporaryDirectory() as td:
    subprocess.run(["pdftohtml", "-xml", "-i", "-q", PDF, os.path.join(td, "a")], check=True, capture_output=True)
    x = open(os.path.join(td, "a.xml")).read()
font = {m.group(1): m.group(2) for m in re.finditer(r'<fontspec id="(\d+)"[^>]*color="(#[0-9a-f]+)"', x)}
COL = {"#175c91": "60", "#9a420b": "60+30 and 60+60", "#744899": "6h"}
his = collections.defaultdict(set); m47 = []
for pg in re.split(r'<page number="', x)[1:]:
    num = int(pg.split('"')[0])
    txt = [(font[m.group(1)], re.sub("<[^>]+>", "", m.group(2)).strip()) for m in re.finditer(r'<text [^>]*font="(\d+)"[^>]*>(.*?)</text>', pg)]
    if num == 47:
        body = [t for c, t in txt if t and t not in ("RNA-seq symbol", "HGNC symbol")]
        i = body.index("The index uses the current HGNC symbol. The original RNA-seq symbols are listed alphabetically.") + 1
        body = [t for t in body[i:] if re.fullmatch(r"[A-Za-z0-9\-\.]+", t)]
        m47 = list(zip(body[0::2], body[1::2]))
        continue
    if num <= 3:
        continue
    for c, t in txt:
        if c in COL and re.fullmatch(r"[A-Z0-9][A-Za-z0-9\-\.]*(\s+[A-Z0-9][A-Za-z0-9\-\.]*)*", t):
            his[COL[c]].update(t.split())
print("Craig's appendix: 60 %d | 60+30 and 60+60 %d | 6 h %d | any %d | page-47 symbol pairs %d" % (
      len(his["60"]), len(his["60+30 and 60+60"]), len(his["6h"]), len(set().union(*his.values())), len(m47)))
to_hgnc = dict(m47)
inv47 = {v: k for k, v in to_hgnc.items()}
pd.DataFrame([(k, g, inv47.get(g, g)) for k in his for g in sorted(his[k])], columns=["interval", "hgnc_symbol", "rna_seq_symbol"]
             ).to_csv("craig_appendix_lists.csv", index=False)

c = pd.read_excel(MS + "current/Figure 05/data curated for craig/Figure 5 data.xlsx", "Classes").set_index("Gene")
up = lambda k: set(c.index[(c["q %s vs mock" % k] < 0.05) & (c["log2 FC %s vs mock" % k] > 0)])
pb = pd.read_csv("rg61_6h_pseudobulk_welch_all_genes.csv").set_index("gene")
ours = {"60": up("60"), "60+30 and 60+60": up("60+30") & up("60+60"), "6h": set(pb.index[(pb.q < 0.05) & (pb.log2fc > 0)])}
pcg = set(pd.read_csv("./analysis/analysis-scrna-seq/expt1_per_cell_tables_20261025/"
                      "expt1_full_raw_counts_mock_hydantoin.csv.gz", usecols=[0]).iloc[:, 0]) - {"PV_genome"}
for k in ours:
    o = {to_hgnc.get(g, g) for g in ours[k]}
    o_pc = {to_hgnc.get(g, g) for g in ours[k] if g in pcg}
    only_his, only_ours = sorted(his[k] - o_pc), sorted(o_pc - his[k])
    print("\n%s: ours %d (protein-coding %d), Craig %d | only Craig %d, only ours %d" % (k, len(ours[k]), len(o_pc), len(his[k]),
          len(only_his), len(only_ours)))
    inv = {v: kk for kk, v in to_hgnc.items()}
    for g in only_his[:40]:
        s = inv.get(g, g); q = {kk: c.at[s, "q %s vs mock" % kk] if s in c.index else np.nan for kk in ("60", "60+30", "60+60")}
        print("   only Craig %-10s in Classes: %s; q 60 %.4g, 60+30 %.4g, 60+60 %.4g; protein-coding in our list: %s" % (
              g, s in c.index, q["60"], q["60+30"], q["60+60"], s in pcg))
    for g in only_ours[:40]:
        print("   only ours  %s" % g)
