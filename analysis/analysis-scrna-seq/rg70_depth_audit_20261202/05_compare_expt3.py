#!/usr/bin/env python3
""" step 5: what expt 3's depth matching (step 2: A median-matched, B common D) does to the placed expt 3 calls.
1. Fig 3 B-C, Fig S3, Table S1: the selection (condition AUC >= 100 in any condition; |log2((AUC per 1,000 + 1) / (mock's + 1))| >= 1
   in any condition -> induced / reduced / both). Unthinned must reproduce 141 / 42 / 1 and Table S1's folds.
   B's AUC is on a thinner scale, so its >= 100 gate is not comparable; B is reported for the folds only.
2. Fig X / Table X early columns: the 123 genes' flags and stars at 60, 60+30, 60+60 from step 4's Fig 5 model.
  ~/Library/jupyterlab-desktop/jlab_server/bin/python3 -I 05_compare_expt3.py | tee 05_compare_expt3.out.txt
"""
import numpy as np, pandas as pd

PC = pd.read_csv("input_protein_coding_genes.csv").gene.values
S1 = pd.read_csv("input_table_s1_fold_changes_placed.csv").set_index("gene")
C = ["Mock", "30 min", "60 min", "90 min", "60 + 30 min", "60 + 60 min"]

def select(run):
    t = pd.read_csv("rg70_expt3_auc_by_condition_%s.csv" % run, header=[0, 1], index_col=0).loc[PC]
    raw, per = t["raw AUC"][C], t["AUC per 1,000 cells"][C]
    lf = np.log2((per[C[1:]] + 1).div(per["Mock"] + 1, axis=0))
    elig = raw.max(1) >= 100
    up, dn = (lf.max(1) >= 1) & elig, (lf.min(1) <= -1) & elig
    s = pd.Series("none", index=lf.index); s[up] = "induced"; s[dn] = "reduced"; s[up & dn] = "both directions"
    return s, lf

sets, lfs = {}, {}
for run in ("unthinned", "A", "C", "B"):
    sets[run], lfs[run] = select(run)
    print("%-9s selection: %s" % (run, sets[run].value_counts().drop("none").to_dict()))
u = sets["unthinned"]; g142 = u.index[u.isin(["induced", "both directions"])]
assert set(g142) == set(S1.index), "unthinned does not reproduce Table S1's 142"
col = {"30 min": "log2 FC vs mock, 30 min", "60 min": "log2 FC vs mock, 60 min", "90 min": "log2 FC vs mock, 90 min",
       "60 + 30 min": "log2 FC vs mock, 60 + 30 min", "60 + 60 min": "log2 FC vs mock, 60 + 60 min"}
d = max((lfs["unthinned"].loc[S1.index, c] - S1[v]).abs().max() for c, v in col.items())
print("unthinned reproduces Table S1's 142 genes and its folds (max |diff| %.4f; the table rounds to 3 dp)" % d)
for run in ("A", "C", "B"):
    ch = sets[run][sets[run] != u]; ch = ch[(u[ch.index] != "none") | (ch != "none")]
    dl = (lfs[run].loc[g142] - lfs["unthinned"].loc[g142])
    note = {"A": " (depth-matched)", "C": " (control: thinned as much as A, depth gap kept)",
            "B": " (B's AUC >= 100 gate is on a thinner scale; not comparable)"}[run]
    print("\n%s: genes whose set changes: %d%s" % (run, len(ch), note))
    if run != "B" and len(ch):
        print(pd.DataFrame({"unthinned": u[ch.index], run: ch,
                            "raw AUC max, unthinned": pd.read_csv("rg70_expt3_auc_by_condition_unthinned.csv", header=[0, 1], index_col=0)["raw AUC"].loc[ch.index].max(1).round(1),
                            "peak |log2 FC| unthinned": lfs["unthinned"].loc[ch.index].abs().max(1).round(3),
                            "peak |log2 FC| " + run: lfs[run].loc[ch.index].abs().max(1).round(3)}).to_string())
    print("  the 142 genes' log2 FC vs mock, matched minus unthinned: median %.4f, 5th-95th percentile %.4f to %.4f, max |diff| %.4f"
          % (np.median(dl.values), np.percentile(dl.values, 5), np.percentile(dl.values, 95), np.abs(dl.values).max()))
    pk_u = lfs["unthinned"].loc[g142].idxmax(1); pk_m = lfs[run].loc[g142].idxmax(1)
    print("  peak condition changes for %d of the 142" % (pk_u != pk_m).sum())

# 2. Fig X / Table X early columns
P = {"60": "c60", "60+30": "c6030", "60+60": "c6060"}
RUNS = ("unthinned", "A", "C", "B")
M = {r: pd.read_csv("rg70_fig5_model_%s.csv" % r).set_index("gene") for r in RUNS}
v1 = pd.read_csv("../rg61_fig_x_20261201/rg61_membership_v1_6h_pseudobulk.csv").set_index("gene")
v2 = pd.read_csv("../rg61_fig_x_20261201/rg61_membership_v2_all_auc.csv").set_index("gene")
alias = {"CDC50A": "TMEM30A"}
genes = [alias.get(g, g) for g in v1.index]
def flags(m):
    f = pd.DataFrame(index=v1.index)
    for k, c in P.items():
        lf = m["log2FC " + c].reindex(genes).values; q = m["q " + c].reindex(genes).values
        f["log2fc_" + k] = lf; f["fold_" + k] = 2 ** lf; f["q_" + k] = q
        f["sig_" + k] = q < 0.05; f["up_" + k] = f["sig_" + k] & (lf > 0); f["bold_" + k] = f["sig_" + k] & (2 ** lf > 2)
    f["iv_60"] = f["up_60"]; f["iv_post"] = f["up_60+30"] & f["up_60+60"]
    f["fold_post_larger"] = f[["fold_60+30", "fold_60+60"]].max(axis=1)
    return f
F = {r: flags(m) for r, m in M.items()}
cols = ["iv_60", "iv_post"] + [x + k for k in P for x in ("sig_", "bold_")]
dv = {c: int((F["unthinned"][c] != v1[c].astype(bool)).sum()) for c in cols}
print("\nFig X early columns, our unthinned model vs RG61's placed v1 flags (Fig 5's q): disagreements %s" % dv)
for r in ("A", "C", "B"):
    print("%s vs unthinned, the 123 genes (+ gained, - lost):" % r)
    for c in cols:
        g = [("+" if F[r].at[x, c] else "-") + x for x in F["unthinned"].index[F["unthinned"][c] != F[r][c]]]
        if g: print("  %-10s %s" % (c, ", ".join(g)))
    for v, V in (("v1", v1), ("v2", v2)):
        mem0 = F["unthinned"].iv_60 | F["unthinned"].iv_post | V.iv_6h.astype(bool)
        mem1 = F[r].iv_60 | F[r].iv_post | V.iv_6h.astype(bool)
        print("  Fig X membership, %s (its own 6 h column): %d -> %d%s" % (v, mem0.sum(), mem1.sum(),
              "" if (mem0 == mem1).all() else "; changes " + ", ".join(("+" if mem1[x] else "-") + x for x in mem0.index[mem0 != mem1])))
out = F["A"].copy(); out.insert(0, "symbol_in_craig_tables", genes)
out.drop(columns=[c for c in out if c.startswith("up_")]).round(6).to_csv("rg70_fig_x_early_columns_depth_matched.csv")
print("wrote rg70_fig_x_early_columns_depth_matched.csv (A: the 123 genes' early folds, q, stars, bold, interval flags)")
