#!/usr/bin/env python3
"""Figure S6 since the 11-20 evening renumbering: old S7 without its A (the expanded heat map of a heat map
that no longer exists); old B-G are A-F; no run 1 / run 2 marking. The heat-map values are still checked, not drawn.
Figure S7 (was S6 until the 11-20 renumbering, G-232) at 8 pt, with the new number on its banner.
 2026-11-20. Same panels and values as the placed page
(fig04_options.py --ruvs 'full' with the heat map, composed by compose_fig10_s6_cvd_20261028.py). Changes:
  - internal construct names replaced (kit rule;): BiCis / PV-RLuc / pMO -> transfection control / replicon /
    infectious virus; "mock stock" -> "mock virus stock"
  - A is drawn as two rows, WT cells over PVR KO cells, so every label sits horizontally at 8 pt (one row needed 5-6 pt);
    the colour key and the time and run keys sit beside the PVR KO row
  - B-G keep their letters and content; they are laid out with the three comparisons as columns (B/C, D/E, F/G) and FOS
    over EGR1, and share one key below (was one key per row at 5.6 pt)
  A log2 fold change vs the untreated libraries of the same genotype, 12 genes x 76 libraries (RUVs k = 1 corrected)
  B-G FOS and EGR1, corrected log2(CPM + 1), 0-90 min: WT cells infection +/- serum (B, C); WT cells infection vs
       supernatants (D, E); PVR KO cells (F, G); grey band = the two untreated libraries' range
VALUES current/Figure S7/data curated for craig/Figure S7 data.xlsx ('raw - counts' for the library design, 'A plotted',
        'B-G plotted'). CHECKS A's fold changes equal corrected minus the same-genotype untreated mean; every B-G point
        equals its library's corrected value in 'A plotted'; the 4 incomplete aliquot libraries are the ones not shown.
OUT Figure S7.{pdf,svg,png} beside this script.
"""
import os, re
import numpy as np, pandas as pd
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
from supp8 import ms, ms_either, page, banner, letter, save, it, HERE, plt

WB = pd.ExcelFile(ms_either("current", "Figure S7", "data curated for craig", names=("Figure S7 data.xlsx", "Figure S6 data.xlsx")))   #
PANEL = ["FOS", "FOSB", "JUN", "JUNB", "EGR1", "EGR2", "EGR3", "IER2", "KLF2", "KLF6", "ATF3", "CCN1"]
meta = WB.parse("raw - counts").set_index("library")[["run", "genotype of the cells sequenced", "condition", "time (min)"]]
meta.columns = ["run", "geno", "condition", "t"]
A = WB.parse("A plotted").set_index("library")
COR = A[["%s log2(CPM + 1), corrected" % g for g in PANEL]]; COR.columns = PANEL
FC = A[["%s log2 FC vs untreated, same genotype" % g for g in PANEL]]; FC.columns = PANEL
BG = WB.parse("B-G plotted")
# ---- checks
geno_of = lambda c: c.split("_to_")[1] if c.startswith("supe_") else ("WT" if "_WT" in c else "KO")
for lib in A.index:
    g = geno_of(meta.loc[lib, "condition"])
    base = COR.loc[meta.index[meta.condition == "untreated_" + g]].mean()
    assert np.abs(COR.loc[lib] - base - FC.loc[lib]).max() < 1e-9, lib
LEFT = ["WT_HAP1_infection_no_serum_60b", "WT_HAP1_infection_no_serum_90b", "WT_infxn_supe_to_KO_60b", "WT_infxn_supe_to_KO_90b"]
assert sorted(A.index[~A["shown in the figure"]]) == sorted(LEFT)
pts = BG.dropna(subset=["library"])
pts = pts[pts.library.isin(A.index)]
for gname in ("FOS", "EGR1"):
    assert np.abs(pts["%s log2(CPM + 1), corrected" % gname].values - COR.loc[pts.library, gname].values).max() < 1e-9
print("checks: 80 libraries' fold changes = corrected - untreated mean (same genotype); %d B-G points equal their corrected "
      "values; the 4 incomplete aliquots are the libraries not shown" % len(pts))

def libs(cond, suf=""):
    if cond.startswith("untreated"):
        return sorted(meta.index[meta.condition == cond])
    out = []
    for s in meta.index[meta.condition == cond]:
        m = re.search(r"_(\d+)([bc]?)$", s)
        if m and m.group(2) == suf and s not in LEFT:
            out.append((int(m.group(1)), s))
    return [s for _, s in sorted(out)]

HEAT = {
    "WT HAP1 cells": [
        ("untreated", [("", [("", "untreated_WT", "")])]),
        ("treated", [("infection", [("", "infection_WT_noserum", "")]),
                     ("infection + serum\n(aliquots a, b, c)", [("", "infection_WT_plusserum", ""), ("", "infection_WT_plusserum", "b"),
                                                                 ("", "infection_WT_plusserum", "c")]),
                     ("mock virus\nstock", [("", "mockstock_WT", "")])]),
        ("supernatant from treated cells", [
            ("infected", [("WT", "supe_WTinfxn_to_WT", ""), ("KO", "supe_KOinfxn_to_WT", "")]),
            ("transfection\ncontrol", [("WT", "supe_WTBiCis_to_WT", ""), ("KO", "supe_KOBiCis_to_WT", "")]),
            ("replicon", [("WT", "supe_WTRLuc_to_WT", ""), ("KO", "supe_KOpRLuc_to_WT", "")]),
            ("infectious\nvirus", [("WT", "supe_WTpMO_to_WT", ""), ("KO", "supe_KOpMO_to_WT", "")])])],
    "PVR KO HAP1 cells": [
        ("untreated", [("", [("", "untreated_KO", "")])]),
        ("treated", [("infection", [("", "infection_KO_noserum", "")]), ("mock virus\nstock", [("", "mockstock_KO", "")])]),
        ("supernatant from\ntreated cells", [
            ("infected", [("WT", "supe_WTinfxn_to_KO", "")]),
            ("transfection\ncontrol", [("WT", "supe_WTBiCis_to_KO", ""), ("KO", "supe_KOBiCis_to_KO", "")]),
            ("replicon", [("WT", "supe_WTpRLuc_to_KO", "")]),
            ("\ninfectious virus", [("WT", "supe_WTpMO_to_KO", "")])])]}     # second line: beside "replicon" at 8 pt

def columns(groups):
    cols, spans = [], {"group": [], "block": [], "sub": []}
    for gi, (glab, blocks) in enumerate(groups):
        if gi: cols.append(None)
        g0 = len(cols)
        for blab, subs in blocks:
            b0 = len(cols)
            for slab, cond, suf in subs:
                s0 = len(cols); cols += libs(cond, suf); spans["sub"].append((s0, len(cols), slab))
            spans["block"].append((b0, len(cols), blab))
        spans["group"].append((g0, len(cols), glab))
    return cols, spans
COLS = {k: columns(v) for k, v in HEAT.items()}
shown = [s for c, _ in COLS.values() for s in c if s]
assert len(shown) == 76 and sorted(shown) == sorted(A.index[A["shown in the figure"]])

PINK, BLUE = "#e8457a", "#1f9fd8"
CMAP = LinearSegmentedColormap.from_list("pinkwhiteblue", [PINK, "#ffffff", BLUE]); CMAP.set_bad("white")
TCOL = {0: "#f0f0f0", 30: "#bdbdbd", 60: "#737373", 90: "#252525"}
RCOL = {"run 1": "#35978f", "run 2": "#dfc27d"}
CW, RH = 0.098, 0.111                       # column width and gene-row height, inches
PW, PH = 1.6, 1.0
CW_KO = 0.138                                # wider: its 4-library blocks carry 8 pt labels
H = 4.7
fig, ax_in = page(H)
banner(fig, H, "Figure S7 · Expanded bulk RNA-seq data")
X0 = 0.62

def heat_row(name, ytop, x0, CW):
    cols, spans = COLS[name]
    w, h = CW * len(cols), RH * len(PANEL)
    ax = ax_in(x0, ytop - 0.18 - h, w, h)
    M = np.array([[FC.loc[s, g] if s else np.nan for s in cols] for g in PANEL])
    im = ax.imshow(M, aspect="auto", cmap=CMAP, vmin=-6, vmax=6, interpolation="nearest")
    ax.set_yticks(range(len(PANEL))); ax.set_yticklabels([it(g) for g in PANEL]); ax.tick_params(axis="y", length=0, pad=2)
    ax.set_xticks([]); [sp.set_visible(False) for sp in ax.spines.values()]
    seen = set()
    for level, lw in (("block", 1.0), ("sub", 0.5)):
        for a, b, _ in spans[level]:
            if a > 0 and cols[a - 1] is not None and a not in seen:
                ax.axvline(a - 0.5, color="white", lw=lw); seen.add(a)
    fig.text((x0 + w / 2) / W_, (ytop - 0.02) / H, name, ha="center", va="top", fontsize=9)
    fig.lines.append(plt.Line2D([(x0 + 0.03) / W_, (x0 + w - 0.03) / W_], [(ytop - 0.155) / H] * 2, color="black", lw=0.7,
                                transform=fig.transFigure, figure=fig))
    yb = ytop - 0.18 - h
    for k, (key, y) in enumerate((("t", yb - 0.04), ("run", yb - 0.16))):
        for i, s in enumerate(cols):
            if s is None: continue
            col = (TCOL[int(meta.loc[s, "t"])] if pd.notna(meta.loc[s, "t"]) else "#ffffff") if key == "t" else RCOL[meta.loc[s, "run"]]
            fig.patches.append(plt.Rectangle(((x0 + i * CW) / W_, (y - 0.1) / H), CW / W_, 0.1 / H, color=col, lw=0,
                                             transform=fig.transFigure, figure=fig))
        fig.text((x0 - 0.06) / W_, (y - 0.05) / H, {"t": "time", "run": "run"}[key], ha="right", va="center", fontsize=8)
    ys = yb - 0.3                                  # producer tier
    first = min(a for a, b, lab in spans["sub"] if lab)      # label sits in the empty tier left of the first producer
    fig.text((x0 + first * CW - 0.08) / W_, ys / H, "producer cells:", ha="right", va="top", fontsize=8, color="#444444")
    for a, b, lab in spans["sub"]:
        if lab: fig.text((x0 + (a + b) / 2 * CW) / W_, ys / H, lab, ha="center", va="top", fontsize=8, color="#444444")
    yt = ys - 0.15
    fig.text((x0 - 0.06) / W_, yt / H, "treatment", ha="right", va="top", fontsize=8)
    for a, b, lab in spans["block"]:
        if lab: fig.text((x0 + (a + b) / 2 * CW) / W_, yt / H, lab, ha="center", va="top", fontsize=8, linespacing=1.0)
    yg = yt - 0.33
    for a, b, lab in spans["group"]:
        fig.lines.append(plt.Line2D([(x0 + a * CW + 0.02) / W_, (x0 + b * CW - 0.02) / W_], [yg / H] * 2, color="black", lw=0.6,
                                    transform=fig.transFigure, figure=fig))
        fig.text((x0 + (a + b) / 2 * CW) / W_, (yg - 0.04) / H, lab, ha="center", va="top", fontsize=8, linespacing=1.0)
    return im, x0 + w, yg - 0.04
W_ = 7.0
# old A (two heat rows and their keys) is cut; heat_row and its checks stay above

# B-G
C = {"inf": "#882255", "serum": "#E69F00", "supe": "#0072B2", "prod": "#9a9a9a"}
STYLE = {"infection + serum (aliquot a)": (C["serum"], "o", 0.9, "-"), "infection + serum (aliquot b)": (C["serum"], "s", 0.9, "-"),
         "infection + serum (aliquot c)": (C["serum"], "^", 0.9, "-"), "infection, no serum": (C["inf"], "o", 0.9, "-"),
         "supernatant, infected WT cells": (C["supe"], "o", 0.9, "-"),
         "supernatant, transfection control in WT cells": (C["prod"], "D", 0.6, "-"),      # the workbook's series names, which
         "supernatant, replicon in WT cells": (C["prod"], "v", 0.6, "-"),                   # took the descriptive construct names
         "supernatant, infectious virus in WT cells": (C["prod"], "s", 0.6, "-"),            # after 11-20 (C7 12-02)
         "infection, no serum (PVR KO cells)": (C["inf"], "o", 0.9, "-"),
         "infection, no serum (WT cells, for reference)": (C["inf"], "o", 0.9, (0, (4, 2)))}
_ps = set(BG[BG.panels.isin(["B, C", "D, E", "F, G"])].series.dropna()) - {"PVR KO cells, min", "PVR KO cells, max"}   # band rows
assert _ps <= set(STYLE), _ps - set(STYLE)                     # no plotted series dropped unseen
#: each series' preparation number (Fig 10 A), bold, before its new name; aliquots keep their letter
PNUM = {"infection + serum (aliquot a)": "1a", "infection + serum (aliquot b)": "1b", "infection + serum (aliquot c)": "1c",
        "infection, no serum": "2", "infection, no serum (PVR KO cells)": "2", "infection, no serum (WT cells, for reference)": "2",
        "supernatant, infected WT cells": "3", "supernatant, transfection control in WT cells": "5",
        "supernatant, replicon in WT cells": "7", "supernatant, infectious virus in WT cells": "9"}
import json
J = {c["lysate"]: {1: 2, 2: 1}.get(c["prep"], c["prep"]) for c in json.load(open(ms("figure work", "fig10-rebuild-data.json")))["cols"]}
for s_, n_ in PNUM.items():                    # the number follows from the 90-min libraries' Fig 10 lysates ( swap applied)
    libs = set(BG[(BG.series == s_) & (BG["time (min)"] == 90)].library)
    assert libs and all(J[re.sub(r"[bc]$", "", l_)] == int(re.match(r"\d+", n_).group()) for l_ in libs), (s_, libs)
print("check: every plotted series is styled; its preparation number equals Fig 10's for its 90-min libraries")
NL = lambda n_, name: r"$\mathbf{%s}$ %s" % (n_, name)
GRID = [("B, C", "WT cells: infection ± serum", "WT cells"), ("D, E", "WT cells: infection vs supernatants", "WT cells"),
        ("F, G", "PVR KO cells", "PVR KO cells")]
LET = {("B, C", "FOS"): "A", ("B, C", "EGR1"): "B", ("D, E", "FOS"): "C", ("D, E", "EGR1"): "D", ("F, G", "FOS"): "E", ("F, G", "EGR1"): "F"}
YL = {}
for g in ("FOS", "EGR1"):
    v = pd.to_numeric(BG["%s log2(CPM + 1), corrected" % g], errors="coerce").dropna().values
    YL[g] = (np.floor(v.min() - 0.3), np.ceil(v.max() + 0.3))
band = {}
for key, gen in (("B-E", "WT cells"), ("F, G", "PVR KO cells")):
    b = BG[BG.panels == key].set_index("series")
    band[gen] = {g: (float(b.loc[gen + ", min", "%s log2(CPM + 1), corrected" % g]), float(b.loc[gen + ", max", "%s log2(CPM + 1), corrected" % g]))
                 for g in ("FOS", "EGR1")}
for gen, geno in (("WT cells", "WT"), ("PVR KO cells", "KO")):     # the band is the two untreated libraries' range
    u = COR.loc[meta.index[meta.condition == "untreated_" + geno]]
    for g in ("FOS", "EGR1"):
        assert abs(band[gen][g][0] - u[g].min()) < 1e-9 and abs(band[gen][g][1] - u[g].max()) < 1e-9
ytopBG = H - 0.45                              # old A (heat rows) not drawn
for ci, (key, head, gen) in enumerate(GRID):
    x0 = 0.62 + ci * 2.33
    fig.text((x0 + PW / 2) / W_, ytopBG / H, head, ha="center", va="top", fontsize=9)
    sub = BG[BG.panels == key]
    for ri, g in enumerate(("FOS", "EGR1")):
        y0 = ytopBG - 0.25 - PH - ri * (PH + 0.36)
        ax = ax_in(x0, y0, PW, PH)
        ax.axhspan(*band[gen][g], color="#d9d9d9", lw=0, zorder=0)
        order = [s for s in STYLE if s in set(sub.series)]
        order = [s for s in order if s.startswith("supernatant, ") and s != "supernatant, infected WT cells"] + \
                [s for s in order if not (s.startswith("supernatant, ") and s != "supernatant, infected WT cells")]
        for s in order:
            d = sub[sub.series == s].sort_values("time (min)")
            col, mk, lw, ls = STYLE[s]
            assert d.iloc[:, 4].nunique() == 1                     # one run per line
            filled = d.iloc[0, 4] == "run 1"
            ax.plot(d["time (min)"], d["%s log2(CPM + 1), corrected" % g], color=col, lw=lw, ls=ls, marker=mk,
                    ms=3.6 if lw > 0.8 else 3.2, mfc=col, mec=col, mew=0.9 if lw > 0.8 else 0.7,
                    zorder=3 if lw > 0.8 else 2)
        ax.set_xticks([0, 30, 60, 90]); ax.set_xlim(-6, 96); ax.set_ylim(*YL[g])
        ax.set_title(it(g), loc="left", pad=2, fontsize=9)
        if ci == 0 and ri == 0:                                 # one y label for both rows
            fig.text(0.31 / W_, (y0 - 0.18) / H, "log2 expression (CPM + 1)", rotation=90, ha="center", va="center", fontsize=8.5)
        if ri == 1: ax.set_xlabel("minutes post treatment")
        letter(fig, H, LET[(key, g)], x0 - 0.5, y0 + PH + 0.2)
yleg = ytopBG - 0.25 - 2 * PH - 0.36 - 0.45
H_ = [Line2D([], [], color=C["serum"], marker=m, ms=3.6, lw=0.9, label=NL("1" + a, "PV-WT, MOI = 1 (+ serum)")) for m, a in (("o", "a"), ("s", "b"), ("^", "c"))]
H_ += [Line2D([], [], color=C["inf"], marker="o", ms=3.6, lw=0.9, label=NL("2", "PV-WT, MOI = 1")),
       Line2D([], [], color=C["inf"], marker="o", ms=3.6, lw=0.9, ls=(0, (4, 2)), label=NL("2", "PV-WT, MOI = 1 (WT cells,\nfor reference, in E and F)")),
       Line2D([], [], color=C["supe"], marker="o", ms=3.6, lw=0.9, label=NL("3", "supernatant, PV-WT, MOI = 10\nin WT cells"))]
H_ += [Line2D([], [], color=C["prod"], marker=m, ms=3.2, lw=0.6, label=NL(n_, "supernatant, %s\nin WT cells" % nm)) for n_, nm, m in
       (("5", "transfected GFP/RFP control", "D"), ("7", "transfected PV replicon", "v"), ("9", "transfected PV RNA", "s"))]
H_ += [plt.Rectangle((0, 0), 1, 1, color="#d9d9d9", lw=0, label="untreated (range of\ntwo libraries)"),
]
LH = 0.85
# 12 entries in 4 columns of 3, filled column by column: spread the two-line labels so no column runs past 5 lines
H_ = [H_[i] for i in range(10)]                   # 3 columns of 4, 3, 3
assert yleg - LH > 0.06, yleg
axL = ax_in(0.15, yleg - LH, 6.75, LH); axL.axis("off")
axL.legend(handles=H_, ncol=3, loc="upper left", frameon=False, borderaxespad=0, handlelength=1.6, columnspacing=0.6,
           labelspacing=0.3, handletextpad=0.4)
print("page %.2f in tall; key from %.2f to %.2f in" % (H, yleg - LH, yleg))

save(fig, os.path.join(HERE, "Figure S7"))   #: S6 -> S7
print("wrote Figure S7.{pdf,svg,png}")
