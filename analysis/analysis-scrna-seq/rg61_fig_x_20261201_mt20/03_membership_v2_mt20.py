#!/usr/bin/env python3
""": Fig 6's membership (version 2, collaborator's choice;) at < 20% mtRNA. 2026-12-06.
's 03_membership.py, version 2 only, with table copied verbatim. The 123 genes (Figs 6A, 7B, 8) are the 10% file's rows.
  early intervals Fig 5's AUC refit: lfc_*_vs_mock and q_*_vs_mock (moderated t, one BH over all tests). At 10% that is the
                   'Classes' sheet read, whose values equal fig5_auc_classes.tsv's; at 20%,../fig5_auc_refit_mt20/mt20/.
  6 h 's depth-matched AUC limma (p5): <run>/rg65_6h_auc_limma_depth_matched_all_genes.csv
Check: check10/ (the 10% TSV + the 10% rerun) reproduces../rg61_fig_x_20261201/rg61_membership_v2_all_auc.csv.
  ~/Library/jupyterlab-desktop/jlab_server/bin/python3 -I 03_membership_v2_mt20.py | tee 03_membership_v2_mt20.out.txt
"""
import hashlib, os, numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SC = os.path.join(HERE, "..")
REF = SC + "/rg61_fig_x_20261201/rg61_membership_v2_all_auc.csv"
F5_10 = "./figure work/fig5 auc refit/fig5_auc_classes.tsv"
F5_20 = SC + "/fig5_auc_refit_mt20/mt20/fig5_auc_classes.tsv"
assert hashlib.md5(open(REF, "rb").read()).hexdigest() == "693e11cf7ba3698c9ee03cdd349bf7fa"
assert hashlib.md5(open(F5_10, "rb").read()).hexdigest() == "28153791be398a1b33d177ab09a1fefd"
R10 = pd.read_csv(REF, index_col=0)
P = list(R10.index); assert len(P) == 123
G6A = list(R10.index[R10.panel == "6A"]); G7B = list(R10.index[R10.panel == "7B"])


def build(f5, run):
    c = pd.read_csv(f5, sep="\t", comment="#").set_index("gene")
    E = pd.DataFrame(index=P)
    for k in ["60", "60+30", "60+60"]:
        E["log2fc_" + k] = c["lfc_%s_vs_mock" % k].reindex(P); E["q_" + k] = c["q_%s_vs_mock" % k].reindex(P)
    a = pd.read_csv(os.path.join(HERE, run, "rg65_6h_auc_limma_depth_matched_all_genes.csv")).set_index("gene")

    def table(v):  # 's, verbatim (v == 2)
        T = E.copy()
        src = a.rename(columns={"log2fc": "log2fc"})
        T["log2fc_6h"] = src["log2fc"].reindex(P); T["q_6h"] = src["q"].reindex(P)
        for k in ["60", "60+30", "60+60", "6h"]:
            T["fold_" + k] = 2 ** T["log2fc_" + k]
            T["sig_" + k] = T["q_" + k] < 0.05
            T["up_" + k] = T["sig_" + k] & (T["log2fc_" + k] > 0)
            T["bold_" + k] = T["sig_" + k] & (T["fold_" + k] > 2)
        T["iv_60"] = T["up_60"]; T["iv_post"] = T["up_60+30"] & T["up_60+60"]; T["iv_6h"] = T["up_6h"]
        T["fold_post_larger"] = T[["fold_60+30", "fold_60+60"]].max(axis=1)
        T["member"] = T.iv_60 | T.iv_post | T.iv_6h
        T["untested"] = T[["q_60", "q_60+30", "q_60+60", "q_6h"]].isna().apply(
            lambda r: ",".join(k[2:] for k, x in r.items() if x), axis=1)
        T.insert(0, "panel", ["6A" if g in G6A else "7B" if g in G7B else "8" for g in T.index])
        return T

    T = table(2)
    cols = ["panel", "member", "iv_60", "iv_post", "iv_6h"] + [x + k for k in ["60", "60+30", "60+60", "6h"] for x in
            ("fold_", "log2fc_", "q_", "sig_", "bold_")] + ["fold_post_larger", "untested"]
    o = T[cols].copy(); o.index.name = "gene"
    o.insert(1, "symbol_in_craig_tables", [{"TMEM30A": "CDC50A"}.get(g, g) for g in o.index])
    out = os.path.join(HERE, run, "rg61_membership_v2_all_auc.csv")
    o.to_csv(out, float_format="%.6g")
    return out, T


out10, T10 = build(F5_10, "check10")
same = open(out10, "rb").read() == open(REF, "rb").read()
assert same, "check10 membership differs from RG61's"
print("check: check10/rg61_membership_v2_all_auc.csv equals RG61's byte for byte (members %d of 123)" % T10.member.sum())
out20, T20 = build(F5_20, "mt20")
m10, m20 = set(T10.index[T10.member]), set(T20.index[T20.member])
print("20%%: members %d of 123 | 60: %d | 60+30 and 60+60: %d | 6 h: %d   (10%%: %d | %d | %d | %d)"
      % (len(m20), T20.iv_60.sum(), T20.iv_post.sum(), T20.iv_6h.sum(), len(m10), T10.iv_60.sum(), T10.iv_post.sum(), T10.iv_6h.sum()))
print("members: out at 20%% %s; in at 20%% %s" % (sorted(m10 - m20), sorted(m20 - m10)))
for k in ["60", "60+30", "60+60", "6h"]:
    ch = [(g, "star" if T10.at[g, "sig_" + k] != T20.at[g, "sig_" + k] else "bold")
          for g in sorted(m10 | m20) if T10.at[g, "sig_" + k] != T20.at[g, "sig_" + k] or T10.at[g, "bold_" + k] != T20.at[g, "bold_" + k]]
    print("  %-6s star or bold changes among members: %s" % (k, ", ".join("%s (%s %s)" % (g, w, "gained" if T20.at[g, ("sig_" if w == "star" else "bold_") + k] else "lost") for g, w in ch) or "none"))
print("wrote mt20/rg61_membership_v2_all_auc.csv")
