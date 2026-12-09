#!/usr/bin/env python3
""" step 3: the 123 genes of Figs 6A, 7B and 8 -> interval flags, folds and stars, in version 1 (collaborator's design: early AUC,
6 h pseudobulk) and version 2 (all AUC). Version 1 is checked against collaborator's Table SX and Table X (01_craig_tables.py).
Sources:
  early (both versions): current/Figure 05/.../Figure 5 data.xlsx 'Classes' (AUC per 1,000 cells, moderated t, one BH over 71,448 tests)
  6 h v1: current/Figure 06/.../6 h matched mock - all genes 20261128.xlsx: log2(raw / host size factor + 0.5), Welch, 3 vs 2,
          untested when raw UMIs over the five samples total < 10 (the Figs 6-8 rule), BH over the tested genes
  6 h v2: depth-matched AUC: 07_depth_matched_auc.py -> 08_auc_6h_limma_depth_matched.R -> rg65_6h_auc_limma_depth_matched_all_genes.csv
The 123: Fig 6A's four curves; Fig 7B's 25 rows as drawn in the placed current/Figure 07/Figure 7.pdf (the 10-27 workbook's
'F7 lipid genes' sheet is an earlier selection: 24 genes, 10 of them not in the placed panel); Fig 8's 94 ('F8 response genes',
identical to the placed Figure 8).
Membership: positive fold and q < 0.05 in at least one interval -- 60; both 60+30 and 60+60; 6 h. The middle interval's fold is
the larger of the two. Stars: q < 0.05 in either direction. Bold: q < 0.05 and fold > 2, unrounded.
  ~/Library/jupyterlab-desktop/jlab_server/bin/python3 -I 03_membership.py | tee 03_membership.out.txt
"""
import numpy as np, pandas as pd
from scipy import stats

MS = "./"
ALIAS = {"CDC50A": "TMEM30A"}                                   # collaborator's / Fig 8 name -> RNA-seq symbol
G6A = ["FOS", "JUN", "EGR1", "IER2"]
G7B = ["SCD", "GPAM", "LPIN1", "DHCR24", "DHCR7", "FDFT1", "FDPS", "HMGCR", "HMGCS1", "HSD17B7", "IDI1", "LSS", "MSMO1", "MVD",
       "SC5D", "SQLE", "CERS2", "SGMS2", "SPTLC1", "PGS1", "CERT1", "TMEM30A", "INSIG1", "PIK3CA", "PI4KA"]
G8 = list(pd.read_excel(MS + "current/Figure 08/data curated for craig/Figure 6-8 source data.xlsx", "F8 response genes",
                        header=4).Gene.dropna().unique())
G8 = [ALIAS.get(g, g) for g in G8]
P = list(dict.fromkeys(G6A + G7B + G8))
assert (len(G6A), len(G7B), len(G8), len(P)) == (4, 25, 94, 123), (len(G7B), len(G8), len(P))

# early, both versions
c = pd.read_excel(MS + "current/Figure 05/data curated for craig/Figure 5 data.xlsx", "Classes").set_index("Gene")
E = pd.DataFrame(index=P)
for k in ["60", "60+30", "60+60"]:
    E["log2fc_" + k] = c["log2 FC %s vs mock" % k].reindex(P); E["q_" + k] = c["q %s vs mock" % k].reindex(P)

# 6 h v1: pseudobulk Welch
h = pd.read_excel(MS + "current/Figure 06/data curated for craig/6 h matched mock - all genes 20261128.xlsx", "6 h (PV-UnaG)")
sf = h[h.gene == "host size factor"].iloc[0]
h = h[h.gene != "host size factor"].set_index("gene")
MK, IN = ["mock_hyd_a", "mock_hyd_c"], ["PV-UnaG_hiMOI_Hyd_%s" % x for x in "ABC"]
raw = h[[s + " raw" for s in MK + IN]].astype(float)
# log2(raw / size factor + 0.5) recomputed at full precision: the file's log2 columns are rounded to 5 dp
lg = pd.DataFrame({s + " log2": np.log2(raw[s + " raw"] / float(sf[s + " raw"]) + 0.5) for s in MK + IN})
assert (lg - h[[s + " log2" for s in MK + IN]].astype(float)).abs().max().max() < 1e-5
tested = (raw.sum(axis=1) >= 10) & (raw.index != "PV_genome")      # host genes only: the file's last row is the viral genome
t, p = stats.ttest_ind(lg.loc[tested, [s + " log2" for s in IN]], lg.loc[tested, [s + " log2" for s in MK]], axis=1, equal_var=False)
pb = pd.DataFrame({"log2fc": lg[[s + " log2" for s in IN]].mean(1) - lg[[s + " log2" for s in MK]].mean(1)})
pb["p"] = np.nan; pb.loc[tested, "p"] = p
ok = pb.p.notna(); pb["q"] = np.nan
pb.loc[ok, "q"] = stats.false_discovery_control(pb.loc[ok, "p"].values, method="bh")
print("6 h pseudobulk: %d host genes; tested (raw total >= 10) %d, of which Welch p defined %d (Craig: BH across 14,207)"
      % ((pb.index != "PV_genome").sum(), tested.sum(), ok.sum()))
assert ok.sum() == 14207
# cross-check against the Figs 6-8 workbook's own 6 h Welch p values
tw = pd.read_excel(MS + "current/Figure 07/data curated for craig/Figure 6-8 data - 6 h mock added.xlsx", "Tests")
tw = tw[(tw.Comparison == "6 h") & (tw.Family.str.startswith("Figs 7-8")) & tw["p now"].notna()].set_index("Gene")
d = (np.log10(pb.p.reindex(tw.index)) - np.log10(tw["p now"])).abs()
print("  check vs 'Figure 6-8 data - 6 h mock added.xlsx' Tests (6 h, %d genes with the same symbol): max |log10 p diff| %.1e" % (d.notna().sum(), d.max()))
assert d.max() < 1e-3   # the workbook stores p to about 6 significant figures (largest gap: MDM2, 0.06%)

# 6 h v2: AUC limma
# (12-01): version 2's 6 h is the DEPTH-MATCHED AUC test (07, 08). The first, unmatched build is kept as
# superseded_rg61_membership_v2_all_auc_not_depth_matched.csv (from rg61_6h_auc_limma_all_genes.csv).
a = pd.read_csv("rg65_6h_auc_limma_depth_matched_all_genes.csv").set_index("gene")

def table(v):
    T = E.copy()
    src = pb if v == 1 else a.rename(columns={"log2fc": "log2fc"})
    T["log2fc_6h"] = src["log2fc"].reindex(P); T["q_6h"] = src["q"].reindex(P)
    for k in ["60", "60+30", "60+60", "6h"]:
        T["fold_" + k] = 2 ** T["log2fc_" + k]
        T["sig_" + k] = T["q_" + k] < 0.05                     # NaN q (untested) -> False
        T["up_" + k] = T["sig_" + k] & (T["log2fc_" + k] > 0)
        T["bold_" + k] = T["sig_" + k] & (T["fold_" + k] > 2)
    T["iv_60"] = T["up_60"]; T["iv_post"] = T["up_60+30"] & T["up_60+60"]; T["iv_6h"] = T["up_6h"]
    T["fold_post_larger"] = T[["fold_60+30", "fold_60+60"]].max(axis=1)
    T["member"] = T.iv_60 | T.iv_post | T.iv_6h
    T["untested"] = ";".join([]) if False else T[["q_60", "q_60+30", "q_60+60", "q_6h"]].isna().apply(
        lambda r: ",".join(k[2:] for k, x in r.items() if x), axis=1)
    T.insert(0, "panel", ["6A" if g in G6A else "7B" if g in G7B else "8" for g in T.index])
    return T

T1, T2 = table(1), table(2)
for v, T in ((1, T1), (2, T2)):
    print("version %d: members %d of 123 | 60: %d | 60+30 and 60+60: %d | 6 h: %d | >2-fold & significant in any column: %d"
          % (v, T.member.sum(), T.iv_60.sum(), T.iv_post.sum(), T.iv_6h.sum(), T.loc[T.member, [c for c in T if c.startswith("bold_")]].any(axis=1).sum()))

# compare version 1 with collaborator
sx = pd.read_csv("craig_table_sx.csv"); sx["gene"] = sx.gene.map(lambda g: ALIAS.get(g, g)); sx = sx.set_index("gene")
tx = pd.read_csv("craig_table_x.csv"); tx["gene"] = tx.gene.map(lambda g: ALIAS.get(g, g))
ours = set(T1.index[T1.member]); his = set(sx.index)
print("\nversion 1 vs Craig: members ours %d, his %d; only ours %s; only his %s" % (len(ours), len(his), sorted(ours - his), sorted(his - ours)))
IVX = {"60": "iv_60", "60+30 and 60+60": "iv_post", "6h": "iv_6h"}
for iv, col in IVX.items():
    h_ = set(tx.gene[tx.interval == iv]); o_ = set(T1.index[T1[col]])
    print("  Table X %-16s ours %2d his %2d; only ours %s; only his %s" % (iv, len(o_), len(h_), sorted(o_ - h_), sorted(h_ - o_)))
mis = []
for g in sorted(his & set(T1.index)):
    for k in ["60", "60+30", "60+60", "6h"]:
        f = T1.at[g, "fold_" + k]; s = bool(T1.at[g, "sig_" + k]); b = bool(T1.at[g, "bold_" + k])
        if not np.isfinite(f) or round(f + 1e-12, 2) != sx.at[g, "fold_" + k] and abs(f - sx.at[g, "fold_" + k]) > 0.0051:
            mis.append((g, k, "fold", round(f, 3) if np.isfinite(f) else None, sx.at[g, "fold_" + k]))
        if s != sx.at[g, "star_" + k]:
            mis.append((g, k, "star", s, sx.at[g, "star_" + k]))
        if b != sx.at[g, "bold_" + k]:
            mis.append((g, k, "bold", b, sx.at[g, "bold_" + k]))
print("  Table SX, 67 genes x 4 columns: %d disagreements (fold beyond 2-dp rounding, star, or bold)" % len(mis))
for m in mis:
    print("    %-9s %-6s %-4s ours %s, Craig %s" % m)

# version 2 vs version 1
m1, m2 = set(T1.index[T1.member]), set(T2.index[T2.member])
print("\nversion 2 vs version 1: members %d vs %d; drop out in v2 %s; new in v2 %s" % (len(m2), len(m1), sorted(m1 - m2), sorted(m2 - m1)))
f6 = pd.DataFrame({"v1_fold_6h": T1["fold_6h"], "v1_q_6h": T1["q_6h"], "v2_fold_6h": T2["fold_6h"], "v2_q_6h": T2["q_6h"]})
lost = f6.loc[sorted((m1 - m2) | (set(T1.index[T1.iv_6h]) - set(T2.index[T2.iv_6h])))]
print("genes up at 6 h in v1 but not v2:\n" + lost.round(4).to_string())
for k in ("p1", "p10"):
    up6 = (a["q_" + k].reindex(P) < 0.05) & (a["log2fc_" + k].reindex(P) > 0)
    mem = T2.iv_60 | T2.iv_post | up6
    print("version 2 at depth %s: members %d; 6 h interval %d; members changed vs p5: %s" % (k, mem.sum(), up6.sum(),
          sorted(set(mem.index[mem]) ^ set(T2.index[T2.member]))))

cols = ["panel", "member", "iv_60", "iv_post", "iv_6h"] + [x + k for k in ["60", "60+30", "60+60", "6h"] for x in
        ("fold_", "log2fc_", "q_", "sig_", "bold_")] + ["fold_post_larger", "untested"]
for v, T in ((1, T1), (2, T2)):
    o = T[cols].copy(); o.index.name = "gene"
    o.insert(1, "symbol_in_craig_tables", [{"TMEM30A": "CDC50A"}.get(g, g) for g in o.index])
    o.to_csv("rg61_membership_v%d_%s.csv" % (v, "6h_pseudobulk" if v == 1 else "all_auc"), float_format="%.6g")
pb.to_csv("rg61_6h_pseudobulk_welch_all_genes.csv", float_format="%.6g", index_label="gene")
print("\nwrote rg61_membership_v1_6h_pseudobulk.csv, rg61_membership_v2_all_auc.csv, rg61_6h_pseudobulk_welch_all_genes.csv")
