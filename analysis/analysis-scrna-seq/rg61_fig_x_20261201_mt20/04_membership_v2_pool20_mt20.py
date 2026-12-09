#!/usr/bin/env python3
""" variant: Fig 6 membership (version 2) at < 20% mtRNA on the 20% gene pool. 2026-12-06.
Fig 6's pool is Fig 6A's 4 genes + Fig 8 B's lipid rows + Fig 9's 94. 03_membership_v2_mt20.py keeps the 10% pool (Fig 8 B's
25 rows). At 20% collaborator's lipid rule gives 23 rows (../fig6-8_remake_mockfix_mt20/figure_cells_mt20.csv), so this runs
03's build unchanged on 4 + 23 + 94 = 121 genes. Writes mt20/rg61_membership_v2_all_auc_pool20.csv.
Check: every gene in both pools has the same row as in mt20/rg61_membership_v2_all_auc.csv.
  ~/Library/jupyterlab-desktop/jlab_server/bin/python3 -I 04_membership_v2_pool20_mt20.py | tee 04_membership_v2_pool20_mt20.out.txt
"""
import csv, hashlib, os, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "03_membership_v2_mt20.py")
FC = os.path.join(HERE, "..", "fig6-8_remake_mockfix_mt20", "figure_cells_mt20.csv")
OUT03 = os.path.join(HERE, "mt20", "rg61_membership_v2_all_auc.csv")
md5 = lambda f: hashlib.md5(open(f, "rb").read()).hexdigest()
print("md5", {os.path.basename(f): md5(f)[:12] for f in (SRC, FC, OUT03)})
src = open(SRC).read()
cut = "\n\nout10, T10 = build(F5_10"
assert src.count(cut) == 1
w = 'os.path.join(HERE, run, "rg61_membership_v2_all_auc.csv")'
assert src.count(w) == 1
ns = {"__file__": SRC}
exec(compile(src.split(cut)[0].replace(w, w.replace(".csv", "_pool20.csv")), SRC, "exec"), ns)

R10 = ns["R10"]
G6A, G7B10, G8 = ns["G6A"], ns["G7B"], list(R10.index[R10.panel == "8"])
rows = [dict(r, gene={"CDC50A": "TMEM30A"}.get(r["gene"], r["gene"])) for r in csv.DictReader(open(FC)) if r["comparison"] == "row"]   # uses the HGNC symbol
L20 = [r["gene"] for r in rows if r["at_20"] == "1"]
assert sorted(r["gene"] for r in rows if r["at_10"] == "1") == sorted(G7B10) and len(L20) == 23
assert not set(L20) & (set(G6A) | set(G8))
ns["G7B"] = L20
ns["P"] = G6A + [g for g in G7B10 if g in L20] + [g for g in L20 if g not in G7B10] + G8
P = ns["P"]; assert len(P) == len(set(P)) == 121

out, T = ns["build"](ns["F5_20"], "mt20")
assert out.endswith("_pool20.csv")
A = pd.read_csv(OUT03, index_col=0, dtype=str); B = pd.read_csv(out, index_col=0, dtype=str)
both = [g for g in P if g in A.index]
assert len(both) == 118 and A.loc[both].equals(B.loc[both]), "shared genes differ"
print("check: the 118 genes in both pools have the same rows as 03's mt20 output")
new = [g for g in L20 if g not in G7B10]; gone = [g for g in G7B10 if g not in L20]
m03 = set(A.index[A.member == "True"]); m = set(T.index[T.member])
print("pool 121 (10%% pool minus %s, plus %s)" % (gone, new))
print("members %d of 121 | 60: %d | 60+30 and 60+60: %d | 6 h: %d" % (len(m), T.iv_60.sum(), T.iv_post.sum(), T.iv_6h.sum()))
print("vs 03 (10%% pool at 20%%, 66 members): lose %s; gain %s" % (sorted(m03 - m), sorted(m - m03)))
for g in new:
    print("  %-7s member %-5s | 60 %s | 60+30 %s | 60+60 %s | 6 h %s" % (g, T.at[g, "member"], *(
        "%+.2f q %.3g" % (T.at[g, "log2fc_" + k], T.at[g, "q_" + k]) for k in ["60", "60+30", "60+60", "6h"])))
print("wrote", os.path.relpath(out, HERE), os.path.getsize(out), "bytes")
