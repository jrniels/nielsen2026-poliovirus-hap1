#!/usr/bin/env python3
"""Figure S5 since the 11-20 evening renumbering.. Two parts, each from the build that drew it before:
  A, B PC1 x PC2 of the 80 bulk libraries before (A) and after (B) the RUVs k = 1 correction, coloured by sequencing run,
        marker = genotype (old S6 A and F-i)
  C one lysate sequenced twice: the typical gene's difference between the two readouts, before and after correction
        (old S6 G; kept as the correction's one independent check, author's pick)
  D, E median 90-min response by preparation, all 40 genes (D) and without FOS, EGR1, JUN (E), Fig 10 A's numbers in
        their own column (old S4 C, D; author: numbers stacked, not text-aligned)
Old S6 B-E and F-ii are cut. Values and checks are the two old builds', unchanged.
VALUES current/Figure S5/data curated for craig/Figure S5 data.xlsx (old S6's workbook); figure work/bulk RNA-seq QC/data;
        current/Figure 10 (plotted data, full expression matrix) and figure work/fig10-rebuild-data.json for D, E.
OUT Figure S5.{pdf,svg,png} beside this script.
"""
import os
import numpy as np, pandas as pd
from matplotlib.lines import Line2D
from supp8 import ms, ms_either, page, banner, letter, save, HERE, plt, it
import json

WB = pd.ExcelFile(ms_either("current", "Figure S6", "data curated for craig", names=("Figure S6 data.xlsx", "Figure S5 data.xlsx")))   # # old S6's workbook
QC = ("figure work", "bulk RNA-seq QC", "data")
V = pd.read_csv(ms(*QC, "supp_bulk_qc_values.csv")).set_index("library")
FV = pd.read_csv(ms(*QC, "s5_F_values_20261028.csv")).set_index("library")
AB = WB.parse("A, B plotted").set_index("library"); AB.columns = ["run", "geno", "tr", "PC1", "PC2"]
C = WB.parse("C plotted"); ETA = C.iloc[:3, 11:16].set_index(C.columns[11])
DE = WB.parse("D, E plotted").set_index("library")
F = WB.parse("F plotted").set_index("library"); F.columns = ["run", "geno", "tr", "PC1", "PC2"]
G = WB.parse("G plotted")
GL = G.iloc[:16].copy()
GM = G[G.lysate.isin(["once in each run", "twice in run 2"])].set_index("lysate").iloc[:, 2:6]

def eta2(score, groups):
    s, g = pd.Series(score).reset_index(drop=True), pd.Series(groups).reset_index(drop=True)
    return float(sum(len(x) * (x.mean() - s.mean()) ** 2 for _, x in s.groupby(g)) / ((s - s.mean()) ** 2).sum())
# ---- checks
assert len(AB) == len(V) == 80 and set(AB.index) == set(V.index)
V = V.loc[AB.index]
assert np.abs(AB.PC1 - V.PC1).max() < 1e-9 and np.abs(AB.PC2 - V.PC2).max() < 1e-9
assert (AB.geno == V.genotype).all() and (AB.run == V.batch.map({"JXW36Q": "run 1", "QL68PM": "run 2"})).all()
for pc in ("PC1", "PC2"):
    for fac, col in (("batch", "run"), ("genotype", "genotype"), ("treatment_type", "treatment"), ("timepoint", "time")):
        assert abs(eta2(V[pc], V[fac]) - ETA.loc[pc, col]) < 1e-6, (pc, fac)
r2 = V[V.batch == "QL68PM"]; E_R2 = eta2(r2.PC2, r2.genotype)
assert abs(E_R2 - ETA.loc["PC2, run 2 only", "genotype"]) < 1e-6
assert np.abs(DE.loc[AB.index].iloc[:, 1] - V.distinct_molecules / 1e6).max() < 1e-9
MED = {b: g.distinct_molecules.median() / 1e6 for b, g in V.groupby("batch")}
dmed = DE.iloc[:2, 8:10].set_index(DE.columns[8]).iloc[:, 0]
assert abs(MED["JXW36Q"] - dmed["run 1"]) < 1e-6 and abs(MED["QL68PM"] - dmed["run 2"]) < 1e-6
RHO = {"all": V.PC1.rank().corr(np.log10(V.distinct_molecules).rank())}
RHO.update({b: g.PC1.rank().corr(g.distinct_molecules.rank()) for b, g in V.groupby("batch")})
drho = DE.iloc[:3, 10:12].set_index(DE.columns[10]).iloc[:, 0]
assert abs(RHO["all"] - drho["all"]) < 1e-6 and abs(RHO["JXW36Q"] - drho["run 1"]) < 1e-6 and abs(RHO["QL68PM"] - drho["run 2"]) < 1e-6
F = F.loc[AB.index]
assert np.abs(F.PC1 - FV.loc[F.index, "PC1_after"]).max() < 1e-9 and np.abs(F.PC2 - FV.loc[F.index, "PC2_after"]).max() < 1e-9
VF = (FV.var_PC1_after_pct.iloc[0], FV.var_PC2_after_pct.iloc[0])
GC = list(GM.columns)
for grp in ("once in each run", "twice in run 2"):
    assert np.abs(GL[GL.group == grp][GC].median().values - GM.loc[grp].values.astype(float)).max() < 1e-9
print("checks: 80 libraries' PC scores and molecules equal the values file; eta squared (8 + run-2 %.2f), run medians, "
      "Spearman (%+.2f, %+.2f, %+.2f), F's scores and G's medians recomputed equal the workbook"
      % (E_R2, RHO["all"], RHO["JXW36Q"], RHO["QL68PM"]))

RUN = {"run 1": "#35978f", "run 2": "#b8860b"}
TR = {"infection": ("infection", "#882255"), "BiCis supernatant": ("transfection-control supernatant", "#D55E00"),
      "PV-RLuc supernatant": ("replicon supernatant", "#000000"), "pMO supernatant": ("infectious-virus supernatant", "#7f7f7f"),
      "mock stock": ("mock virus stock", "#DDCC77"), "untreated": ("untreated", "#56B4E9"),
      "supernatant, infected cells": ("supernatant, infected cells", "#0072B2")}
assert set(AB.tr) == set(TR)
MK = {"WT": "o", "KO": "s"}
VAR = (66.3, 13.7)     # from the workbook's 'raw - libraries' note; asserted below
note = [c for c in WB.parse("raw - libraries", nrows=1).columns if str(c).startswith("PCA:")][0]
assert "PC1 66.3%, PC2 13.7%" in note

def pca(ax, X, key, pal, s=16):
    for lvl in pal:
        col = pal[lvl] if key == "run" else pal[lvl][1]
        for g, mk in MK.items():
            d = X[(X[key] == lvl) & (X.geno == g)]
            ax.scatter(d.PC1, d.PC2, s=s, marker=mk, facecolors=col if g == "WT" else "white", edgecolors=col, linewidths=1.0)

# ---- D, E values (old S4 C, D; build_s7.py in s7 bulk 20261119, unchanged)
CUR10 = ("current", "Figure 11", "data curated for craig")      #: Fig 10 -> 11
D10 = json.load(open(ms("figure work", "fig10-rebuild-data.json"))); P10 = D10["panels"]["nhlbi"]; GENES10 = P10["genes"]
COLS10 = D10["cols"]; OMIT = P10["omitted"]
for col in COLS10: col["prep"] = {1: 2, 2: 1}.get(col["prep"], col["prep"])   # Fig 10 A swapped 1 and 2 (11-30)
cm = pd.read_excel(ms_either(*CUR10, "full expression matrix", names=("Figure 11 - full expression matrix, raw and corrected.xlsx", "Figure 10 - full expression matrix, raw and corrected.xlsx")),
                   sheet_name="corrected log2(CPM+1)").drop_duplicates("gene_name").set_index("gene_name")
R10 = pd.DataFrame(index=GENES10, dtype=float)
for col in COLS10:
    L = col["lysate"]; copies = [k for k in cm.columns if k in (L, L + "b", L + "c")]
    ref = ["%s_HAP1_untreated_%s" % (col["recip"], s_) for s_ in "ab"]
    R10[L] = cm.loc[GENES10, copies].astype(float).mean(axis=1) - cm.loc[GENES10, ref].astype(float).mean(axis=1)
MED10 = {"all": R10.median(axis=0), "omit": R10.loc[[g for g in GENES10 if g not in OMIT]].median(axis=0)}
dev = max(max(abs(MED10["all"][k] - v) for k, v in P10["median_full"].items()),
          max(abs(MED10["omit"][k] - v) for k, v in P10["median_omit"].items()))
assert dev < 1e-9 and sorted(OMIT) == ["EGR1", "FOS", "JUN"], dev
print("check: 18 x 2 preparation medians equal fig10-rebuild-data.json (max |diff| %.1e)" % dev)
VAL = {(col["prep"], col["recip"], k): MED10[k][col["lysate"]] for col in COLS10 for k in MED10}
NAME = {1: "PV-WT, MOI = 1 (+ serum)", 2: "PV-WT, MOI = 1", 11: "HeLa mock virus stock",     #: Fig 10 A's
        3: "WT donor, PV-WT, MOI = 10", 4: "PVR KO donor, PV-WT, MOI = 10",                 # new names; donor labels kept
        5: "WT donor, transfected GFP/RFP control", 6: "PVR KO donor, transfected GFP/RFP control",
        7: "WT donor, transfected PV replicon", 8: "PVR KO donor, transfected PV replicon",
        9: "WT donor, transfected PV RNA", 10: "PVR KO donor, transfected PV RNA"}
GROUPS = [("stock treatment", [1, 2, 11]), ("supernatant transfer", [3, 4, 5, 6, 7, 8, 9, 10])]
WTc, KOc = "black", "#D55E00"

# ---------------- page
H = 7.45
fig, ax_in = page(H)
banner(fig, H, "Figure S6 · Leading axes of variation and library complexity in the bulk RNA-seq data")
yt = H - 0.72
for k, (X, var, t) in enumerate(((AB, VAR, "before correction"), (F, VF, "after correction (RUVs)"))):
    ax = ax_in(0.6 + k * 1.95, yt - 1.5, 1.4, 1.5)
    pca(ax, X, "run", RUN, s=15)
    ax.set_xlabel("PC1 (%.1f%%)" % var[0]); ax.set_ylabel("PC2 (%.1f%%)" % var[1], labelpad=1)
    ax.set_title(t, pad=4, fontsize=8.5)
    letter(fig, H, "AB"[k], 0.06 + k * 1.95, H - 0.42)
    if k == 0: axA = ax
axA.legend(handles=[Line2D([], [], marker="o", ls="none", ms=4.5, color=c, label=l) for l, c in RUN.items()] +
           [Line2D([], [], marker="o", ls="none", ms=4.5, color="#555555", label="WT (filled)"),
            Line2D([], [], marker="s", ls="none", ms=4.5, color="#555555", mfc="white", label="PVR KO (open)")],
           frameon=False, ncol=4, loc="upper left", bbox_to_anchor=(-0.3, -0.34), borderaxespad=0, handletextpad=0.2,
           columnspacing=0.8, handlelength=1.0)
axG = ax_in(4.9, yt - 1.4, 2.0, 1.4)
GS = {"once in each run": ("#54278f", "-"), "twice in run 2": ("#9e9ac8", (0, (3, 2)))}
for grp, (col, ls) in GS.items():
    d = GL[GL.group == grp]
    for _, r in d.iterrows():
        axG.plot([0, 1, 2], r[GC[:3]].values.astype(float), color=col, lw=0.8, ls=ls, alpha=0.85, marker="o", ms=3.8, mfc=col, mec=col)
        axG.plot([3], [float(r[GC[3]])], color=col, marker="o", ms=3.8, alpha=0.85, ls="none")
    for k, c in enumerate(GC):
        axG.plot([k - 0.3, k + 0.3], [float(GM.loc[grp, c])] * 2, color=col, lw=2.0, ls=ls, solid_capstyle="butt", zorder=4)
axG.set_xticks(range(4)); axG.set_xticklabels(["as\nsequenced", "adjusted\nfor run\nonly", "corrected\n(RUVs)", "read\ncounting\nalone"])
axG.tick_params(axis="x", length=0, pad=3); axG.set_xlim(-0.45, 3.45)
axG.set_ylim(1, 2.3); axG.set_yticks([1, 1.5, 2]); axG.set_yticklabels(["1×", "1.5×", "2×"])
axG.set_ylabel("typical difference per gene\nbetween the two readouts")
axG.set_title("one lysate, sequenced twice", pad=4, fontsize=8.5)
axG.legend(handles=[Line2D([], [], color=GS["once in each run"][0], lw=0.8, marker="o", ms=3.8, label="once in each run (%d)" % (GL.group == "once in each run").sum()),
                    Line2D([], [], color=GS["twice in run 2"][0], lw=0.8, ls=(0, (3, 2)), marker="o", ms=3.8, label="twice in run 2 (%d)" % (GL.group == "twice in run 2").sum()),
                    Line2D([], [], color="#555555", lw=1.8, label="median")], frameon=False, loc="upper right", borderaxespad=0,
           handlelength=1.6, labelspacing=0.3)
letter(fig, H, "C", 4.1, H - 0.42)

# D, E: one row per preparation; numbers in their own column, names right-aligned against the axis
RH, GAP, TOP = 0.205, 0.30, H - 3.85
XL = (-0.05, 0.85); XP0, PW_ = 2.72, 1.85                 #: longer names (was 2.45, 2.0)
for j, (key, sub) in enumerate((("all", "all 40 genes"), ("omit", it("FOS") + ", " + it("EGR1") + ", " + it("JUN") + " omitted"))):
    x0 = XP0 + j * 2.3
    letter(fig, H, "DE"[j], (0.06 if j == 0 else x0 - 0.3), TOP + 0.62)
    fig.text(x0 / 7.0, (TOP + 0.36) / H, sub, fontsize=9, va="bottom")
    y = TOP
    for gi, (g, preps) in enumerate(GROUPS):
        h = RH * len(preps)
        ax = ax_in(x0, y - h, PW_, h)
        for r, p in enumerate(preps):
            pts = {rc: VAL[(p, rc, key)] for rc in ("WT", "KO") if (p, rc, key) in VAL}
            if len(pts) == 2:
                ax.plot([pts["WT"], pts["KO"]], [r, r], color="0.55", lw=0.8, zorder=1)
            if "WT" in pts: ax.scatter(pts["WT"], r, s=22, color=WTc, zorder=3)
            if "KO" in pts: ax.scatter(pts["KO"], r, s=22, marker="s", facecolor="none", edgecolor=KOc, lw=1.0, zorder=4)
        ax.set_ylim(len(preps) - 0.5, -0.5); ax.set_xlim(*XL); ax.set_yticks(range(len(preps)))
        ax.set_yticklabels([NAME[p] for p in preps] if j == 0 else [])
        ax.tick_params(axis="y", length=0); ax.axvline(0, color="0.75", lw=0.6, zorder=0)
        if j == 0:
            for r, p in enumerate(preps):                      # the preparation number, right-aligned in its own column
                ax.text(-(XP0 - 0.3) / PW_, r, str(p), transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=8, fontweight="bold")   #
            ax.text(-0.02, 1.0 + 0.04 / h, g, transform=ax.transAxes, fontweight="bold", va="bottom", ha="right")
        if gi < len(GROUPS) - 1:
            ax.set_xticks([]); ax.spines["bottom"].set_visible(False)
        else:
            ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8]); ax.set_xlabel("median response at 90 min, log2")
        y -= h + GAP
axK = ax_in(4.6, 0.06, 2.3, 0.25); axK.axis("off")
axK.legend(handles=[Line2D([], [], lw=0, marker="o", ms=5, color=WTc, label="WT recipient"),
                    Line2D([], [], lw=0, marker="s", ms=5, mfc="none", mec=KOc, mew=1.0, label="PVR KO recipient")],
           loc="lower right", frameon=False, borderaxespad=0, ncol=2, columnspacing=1.0, handletextpad=0.3)
# the names must clear the number column
fig.canvas.draw(); rr = fig.canvas.get_renderer()
lab_x0 = min(t.get_window_extent(rr).x0 for a in fig.axes for t in a.get_yticklabels() if t.get_text() in NAME.values()) / fig.dpi
assert lab_x0 > 0.3 + 0.05, lab_x0

save(fig, os.path.join(HERE, "Figure S6"))   #: S5 -> S6
print("wrote Figure S6.{pdf,svg,png}")
