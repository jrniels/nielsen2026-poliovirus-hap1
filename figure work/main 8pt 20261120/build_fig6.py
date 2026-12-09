#!/usr/bin/env python3
"""Figure 6 at 8 pt (author 11-20 15:35). F dropped and C-E stacked on the right. 2026-11-20. A copy of fig6-8 remake/fig6/fig6_remake.py (which
reproduces the placed Figure 6 word for word; its draft-vector comparisons are dropped, the draft is no longer on disk) with
every text >= 8 pt: page 7.0 x 9.4 in; C-F x labels angled; B's functions wrapped narrower and its key stacked; log2
without a subscript. C-E on AUC per 1,000 cells, see below.

Figure 6 remake (panels A-F), from the curated source data, per author's notes on collaborator's draft.
  A per-cell scaled density curves (Gaussian KDE of log-normalized values, zeros included, Scott bandwidth,
     512 points, each curve divided by its own peak; method of fig5_panels.py panel D),
     Mock / 60 (Expt 3) and Mock (Expt 1) / 6 h stock 1 (Expt 1; mock_hyd_b, 81 cells, excluded)
  B one network replacing B(i) + B(ii): regulators -> targets, each target with its function
  C-F per-sample RNA profiles, collaborator's design, house condition colours; each experiment centred on its own mock
     (6 h compared with the matched Expt 1 mock, author's decision 2026-11-10)
C-E values: per-sample log2(AUC per 1,000 cells + 1) minus the mean of the experiment's own mock samples (Fig 3's
AUC; column log2fc_vs_mean_of_own_mock_samples; expt 1 at mtRNA <= 10%). Asterisks: limma moderated t, q < 0.05
(BH over the genes shown). Replicates: expt 3 = independently infected aliquots of one cell suspension; expt 1 = three
6 h samples vs mock_hyd_a + mock_hyd_c. Nothing is recomputed here. Bars = mean of the plotted samples (== logFC).: expt 1 now on 's depth-matched AUC (p5: 1,252 molecules per cell, mean of 20 draws); its
points are log2(AUC + 1) minus the mock mean, its stars 's moderated t (q < 0.05), bars == log2fc.
Regulatory evidence from the source workbook.
Run: python3 fig6_remake.py (paths are relative to this file's parent folder, fig678/)
"""
import os, sys, csv, textwrap
import xml.etree.ElementTree as ET
import numpy as np, openpyxl, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, PathPatch
from matplotlib.path import Path
from matplotlib.lines import Line2D
from scipy.stats import gaussian_kde

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "supp 8pt 20261120"))
from supp8 import ms, diss, save
BASE = ms("figure work", "fig6-8 remake")
sys.path.insert(0, BASE)
sys.dont_write_bytecode = True     # keep fig678/ free of __pycache__
import style
def _bg(fig, on):  # kit: vector/PDF carry no background rectangle (hide patches, never transparent=True); PNG keeps white
    fig.patch.set_visible(on)
    for a in fig.axes: a.patch.set_visible(on)


SRC = os.path.join(BASE, "inputs", "Figure 6-8 source data.xlsx")
EXPT3 = diss("analysis", "analysis-scrna-seq", "rg12_per_cell_tables_20261023", "expt3_142genes_per_cell_normalized.xlsx")
EXPT1 = os.path.join(BASE, "inputs", "expt1_6h_stock1_hydantoin_IEG_lognorm.csv")
EXPT1M = os.path.join(BASE, "inputs", "expt1_mock_hydantoin_IEG_lognorm.csv")
PSV = os.path.join(BASE, "inputs", "per_sample_values.csv")
TESTS = os.path.join(BASE, "inputs", "tests_old_vs_new.csv")
AUC = diss("analysis", "analysis-scrna-seq", "rc47_fig6_auc_20261120", "rc47_fig6_auc_per1000.csv")          #
MODT = diss("analysis", "analysis-scrna-seq", "rc49_fig6_moderated_t_20261120", "rc49_fig6_moderated_t.csv")  #
DM = diss("analysis", "analysis-scrna-seq", "rg61_fig_x_20261201")                                            #
DM_AUC, DM_TEST = os.path.join(DM, "rg65_auc_per1000_depth_matched_p5.csv"), os.path.join(DM, "rg65_fig6ce_6h_depth_matched_tests.csv")
DRAFT_SVG = os.path.join(BASE, "inputs", "Figure 6 (Craig draft).svg")
OUT = HERE

plt.rcParams.update(style.RC)
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "xtick.labelsize": 8, "ytick.labelsize": 8})   #
# local addition (not in style.RC): mathtext (log$_2$) in the same sans font as the text
plt.rcParams.update({"mathtext.fontset": "custom", "mathtext.rm": "sans", "mathtext.it": "sans:italic",
                     "mathtext.bf": "sans:bold", "mathtext.sf": "sans", "mathtext.cal": "sans"})
INK = "0.1"
CKEY = {"mock": "Mock", "60": "60", "60+60": "60+60", "6h_stock1": "6 h"}   # sheet condition -> style.COND key
IEG = ["FOS", "JUN", "EGR1", "IER2"]
M1 = "Mock (Expt 1)"
# local addition (not in style.COND): Expt 1 mock = light tint (60% toward white) of the 6 h colour, so the pair reads
def _tint(hx, t):
    rgb = [int(hx[i:i + 2], 16) for i in (1, 3, 5)]
    return "#" + "".join(f"{round(v + t * (255 - v)):02x}" for v in rgb)
COND = dict(style.COND, **{M1: _tint(style.COND["6 h"], 0.6)})
ORDER = ["Mock", "60", "60+60", M1, "6 h"]               # C-F x axis; divider between 60+60 and Mock (Expt 1)
XLAB = {M1: "6 h\nmock", "60": "60 min"}   # author 11-20: "60 min" beside "6 h"; "60+60" stays bare # display label; M1 stays the data key (internal batch names never drawn)

# ------------------------------------------------------------------ source workbook
wb = openpyxl.load_workbook(SRC, data_only=True)

def table(sheet, header_first):
    """rows below the header row whose first cell == header_first, as dicts (title rows above are skipped)"""
    rows = list(wb[sheet].iter_rows(values_only=True))
    h = next(i for i, r in enumerate(rows) if r[0] == header_first)
    hdr = rows[h]
    return [dict(zip(hdr, r)) for r in rows[h + 1:] if r[0] is not None]

reprows = table("Replicate RNA", "Gene")
evid = table("F6 target evidence", "Panel")

GROUPS = [  # panel, title, genes
    ("C", "FOS/JUN-associated genes", ["PTGS2", "EZR"]),
    ("D", "JUN-associated genes", ["ATF3", "RHOB"]),
    ("E", "EGR1-associated genes", ["GDF15", "CDKN1A"]),
    # F (SPP1, ACOT2) dropped: 0-2 reads per sample on either measure; B keeps the IER2 branch
]
CF_GENES = [g for _, _, gs in GROUPS for g in gs]
samples = {}   # (gene, cond) -> [(replicate letter, log2 FC vs mean of own mock samples, AUC per 1,000)]
with open(AUC) as fh:
    for r in csv.DictReader(fh):
        if r["gene"] in CF_GENES and r["condition"] in ORDER and r["cell_filter"] in (">=500 genes", "mtRNA <= 10%"):
            samples.setdefault((r["gene"], r["condition"]), []).append(
                (r["sample"][-1].upper(), float(r["log2fc_vs_mean_of_own_mock_samples"]), float(r["auc_per_1000"])))
assert all(len(v) == (3 if c == "6 h" else 2) for (g, c), v in samples.items()) and len(samples) == len(CF_GENES) * len(ORDER)
qnew, modt = {}, {}   # (gene, condition) -> q (BH over shown genes), logFC; mocks untested
with open(MODT) as fh:
    for r in csv.DictReader(fh):
        c = r["comparison"].split(" vs ")[0]
        if r["gene"] in CF_GENES and c in ORDER:
            qnew[(r["gene"], c)] = float(r["q_bh_over_shown"]); modt[(r["gene"], c)] = float(r["logFC"])
#: expt 1 (6 h mock, 6 h) on 's depth-matched AUC (every 6 h
# and 6 h mock cell thinned to 1,252 molecules, the 6 h cells' 5th percentile; mean of 20 draws). Expt 3 is unchanged (its
# depths already agree). Points = log2(AUC + 1) minus the mean over mock_hyd_a and mock_hyd_c; stars = 's moderated t at p5.
import pandas as _pd
_A = _pd.read_csv(DM_AUC, index_col=0); _T = _pd.read_csv(DM_TEST); _T = _T[_T.depth == "p5"].set_index("gene")
_L = np.log2(_A.loc[CF_GENES] + 1); _mm = _L[["mock_hyd_a", "mock_hyd_c"]].mean(axis=1)
DMREF = {}
for g in CF_GENES:
    for c, cols in ((M1, ["mock_hyd_a", "mock_hyd_c"]), ("6 h", ["PV-UnaG_hiMOI_Hyd_A", "PV-UnaG_hiMOI_Hyd_B", "PV-UnaG_hiMOI_Hyd_C"])):
        samples[(g, c)] = [(k[-1].upper(), float(_L.at[g, k] - _mm[g]), float(_A.at[g, k])) for k in cols]
        for rep, y, _ in samples[(g, c)]: DMREF[(g, c, rep)] = y
    qnew[(g, "6 h")] = float(_T.at[g, "q_bh_over_shown"]); modt[(g, "6 h")] = float(_T.at[g, "log2fc"])
assert all(abs(np.mean([y for _, y, _ in samples[(g, "6 h")]]) - modt[(g, "6 h")]) < 6e-4 for g in CF_GENES)

# ------------------------------------------------------------------ per-cell values (panel A)
A_COND = ["Mock", "60", M1, "6 h"]      # 60+60 deliberately omitted, as in the current 6A
cells = {}
wb3 = openpyxl.load_workbook(EXPT3, read_only=True, data_only=True)
for sh, lab in (("mock", "Mock"), ("60 min", "60")):
    for r in wb3[sh].iter_rows(values_only=True):
        if r[0] in IEG:
            cells[(r[0], lab)] = np.array(r[1:], float)
with open(EXPT1) as fh:
    rows = list(csv.reader(fh))
rep6 = [h.split(" ")[0] for h in rows[0][1:]]
for r in rows[1:]:
    if r[0] in IEG:
        cells[(r[0], "6 h")] = np.array(r[1:], float)
with open(EXPT1M) as fh:
    rows = list(csv.reader(fh))
repm = [h.split(" ")[0] for h in rows[0][1:]]
keep = np.array([p in ("mock_hyd_a", "mock_hyd_c") for p in repm])     # mock_hyd_b (81 cells) excluded
for r in rows[1:]:
    if r[0] in IEG:
        cells[(r[0], M1)] = np.array(r[1:], float)[keep]

# ------------------------------------------------------------------ figure layout (inches -> figure fractions)
W, H = 7.0, 9.0                         # ASM box
fig = plt.figure(figsize=(W, H))
def ax_in(x, y, w, h, **kw):  # axes from inches (x, y = lower-left)
    return fig.add_axes([x / W, y / H, w / W, h / H], **kw)
def label(x, y, letter, title=None):
    fig.text(x / W, y / H, letter, fontsize=12, weight="bold", va="baseline", ha="left", color=INK)
    if title:
        fig.text((x + 0.24) / W, y / H, title, fontsize=9, weight="bold", va="baseline", ha="left", color=INK)
fig.text(0.1 / W, (H - 0.1) / H, "Figure 7 · Early-response regulators and literature-associated genes in the six-hour\nstock 1 samples",
         fontsize=10, weight="bold", va="top", ha="left", color=INK, linespacing=1.15)   # the legend's title

drawn = {"edges": [], "stars": [], "points": [], "bars": []}

# ------------------------------------------------------------------ A: scaled density
LM, RM = 0.52, 0.06                      # left margin (y labels), right margin
A_TOP = H - 0.78
aw_gap = 0.30
aw = (W - LM - RM - 3 * aw_gap) / 4
A_H = 1.25
label(0.05, A_TOP + 0.24, "A", "Immediate early gene expression at 6 h")
ncell = {}
for k, g in enumerate(IEG):
    ax = ax_in(LM + k * (aw + aw_gap), A_TOP - A_H, aw, A_H)
    xmax = 0
    for c in A_COND:
        v = cells[(g, c)]; ncell.setdefault(c, set()).add(len(v))
        kde = gaussian_kde(v, bw_method="scott"); x = np.linspace(0, v.max() * 1.05, 512)
        y = kde(x); y = y / y.max(); lw = 1.0
        ax.plot(x, y, color=COND[c], lw=lw, solid_capstyle="round", label=XLAB.get(c, c).replace("\n", " "), path_effects=style.stroke(lw))
        xmax = max(xmax, x.max())
    ax.set_xlim(0, xmax); ax.set_ylim(0, 1.05)
    ax.set_yticks([0, 0.5, 1])
    ax.set_title(g, fontsize=9, loc="left", style="italic", pad=2, color=INK)
    if k == 0:
        ax.set_ylabel("scaled density", fontsize=8.5)
    else:
        ax.set_yticklabels([])
    if k == 0:    # FOS panel has the free upper-right space
        ax.legend(frameon=False, fontsize=8, loc="upper right", handlelength=1.4, borderaxespad=0.1,
                  labelspacing=0.3)

fig.text((LM + (W - LM - RM) / 2) / W, (A_TOP - A_H - 0.2) / H, "log-normalized expression", ha="center", va="top",
         fontsize=8.5, color=INK)          # one x title for the four panels
# ------------------------------------------------------------------ C-F geometry
PW = 2.94                                # width of each two-plot group (all four groups equal)
XR = W - RM - PW                         # left edge of the right-hand groups (C, D, F)
pair_gap = 0.16
def pair_axes(x0, ytop, h):
    w = (PW - pair_gap) / 2
    return [ax_in(x0, ytop - h, w, h), ax_in(x0 + w + pair_gap, ytop - h, w, h)]

P_H = 1.23                               # C-F axes height (1.42 before the 9-in cap; 1.28 before the banner title)
ROW1 = A_TOP - A_H - 0.85                # top of C axes
ROW2 = ROW1 - P_H - 0.95                 # top of D axes
ROW3 = ROW2 - P_H - 0.95                 # top of E axes
XS = {c: i + (0.3 if i >= 3 else 0) for i, c in enumerate(ORDER)}   # extra gap at the experiment divider
XDIV = 2.65
OFF = {2: [-0.10, 0.10], 3: [-0.17, 0.0, 0.17]}
MK = {"A": "o", "B": "^", "C": "s"}

def profile_group(axs, letter, title, genes, raw):
    vals = [v for g in genes for c in ORDER for _, l2, u in samples[(g, c)] for v in [(u if raw else l2)]]
    lo, hi = min(vals + [0]), max(vals)
    top = hi + (0.55 if not raw else 0.35)
    for j, (ax, g) in enumerate(zip(axs, genes)):
        for c in ORDER:
            s = sorted(samples[(g, c)])
            xs = [XS[c] + o for o in (OFF[3][::2] if [r[0] for r in s] == ["A", "C"] else OFF[len(s)])]
            for x, (rep, l2, u) in zip(xs, s):
                y = u if raw else l2
                ax.scatter([x], [y], s=15, marker=MK[rep], facecolor=COND[c], edgecolor="black",
                           linewidth=0.5, zorder=3, clip_on=False)
                drawn["points"].append((g, c, rep, y))
            mean = float(np.mean([u if raw else l2 for _, l2, u in s]))
            ax.plot([XS[c] - 0.27, XS[c] + 0.27], [mean, mean], color=INK, lw=1.0, zorder=4, solid_capstyle="butt")
            drawn["bars"].append((g, c, mean))
            q = qnew.get((g, c))          # 60, 60+60 vs Expt 3 mock; 6 h vs Expt 1 mock; none for mocks
            if q is not None and q < 0.05:
                ymax = max(u if raw else l2 for _, l2, u in s)
                ax.annotate("*", (XS[c], ymax), xytext=(0, 1.5), textcoords="offset points", ha="center",
                            va="bottom", fontsize=11, weight="bold", color=INK, annotation_clip=False)
                drawn["stars"].append((g, c))
        ax.axvline(XDIV, **style.DIVIDER, zorder=1)
        if not raw:
            ax.axhline(0, color="0.55", lw=0.5, ls=(0, (3, 2)), zorder=1)
        ax.set_xlim(-0.5, 4.8); ax.set_ylim(min(lo - 0.25, -0.35) if not raw else -0.15, top)
        ax.set_xticks([XS[c] for c in ORDER]); ax.set_xticklabels([XLAB.get(c, c).replace("\n", " ") for c in ORDER], fontsize=8, rotation=45,
                                                             ha="right", rotation_mode="anchor")
        ax.tick_params(axis="x", length=2.5, pad=2)
        ax.set_yticks([0, 1, 2] if raw else [0, 2, 4])
        ax.set_title(g, fontsize=9, loc="left", style="italic", pad=2, color=INK)
        if j == 0:
            ax.set_ylabel("log2 fold change vs mock\n(AUC per 1,000 cells)", fontsize=8, labelpad=2)
        else:
            ax.set_yticklabels([])
    pos = axs[0].get_position()
    label(pos.x0 * W - 0.47, pos.y1 * H + 0.2, letter, title)

C_axes = pair_axes(XR, ROW1, P_H)
D_axes = pair_axes(XR, ROW2, P_H)
E_axes = pair_axes(XR, ROW3, P_H)         # C, D, E stacked on the right; B takes the whole left column
for axs, (letter, title, genes) in zip((C_axes, D_axes, E_axes), GROUPS):
    profile_group(axs, letter, title, genes, raw=(letter == "F"))

# ------------------------------------------------------------------ B: network (B(i) + B(ii) in one panel)
NODE = {"6C": "FOS/JUN (AP-1)"}          # panel 6C rows: FOS and JUN both reported for each target -> AP-1 node
def node_of(r):
    return NODE.get(r["Panel"], r["Regulator"])
def is_direct(r):  # TRRUST v2 activation record -> solid; downstream readout -> dashed
    return r["Reported mode"] == "Activation" and "TRRUST" in r["Species and context"]
order, func, edges = [], {}, {}
for r in evid:
    n = node_of(r)
    if n not in order: order.append(n)
    func[r["Target"]] = r["Gene function"]
    edges.setdefault((n, r["Target"]), set()).add(is_direct(r))
assert all(len(v) == 1 for v in edges.values()), "mixed evidence type within one edge"
targets = {n: [t for (m, t) in edges if m == n] for n in order}

bx0, bx1 = 0.0, XR - 0.55
by1 = ROW1 - 0.12                        # top of B area (just under the B/C title line)
by0 = ROW3 - P_H - 0.42                  # bottom of B area (aligned with E x labels)
axB = ax_in(bx0, by0, bx1 - bx0, by1 - by0); axB.axis("off")
axB.set_xlim(0, bx1 - bx0); axB.set_ylim(0, by1 - by0)   # data units = inches
label(0.05, ROW1 + 0.20, "B")   # same baseline as C; the title wraps (8 pt rule) so it ends before C
fig.text(0.29 / W, (ROW1 + 0.20) / H, "Literature-supported targets\nand downstream readouts", fontsize=9, weight="bold",
         va="baseline", ha="left", color=INK, linespacing=1.15, transform=fig.transFigure)
BH = by1 - by0
key_h = 0.50
slot = (BH - key_h - 0.10) / (sum(len(v) for v in targets.values()) + 0.6 * (len(order) - 1))
y = BH - 0.08 - slot / 2
ypos = {}
for i, n in enumerate(order):
    for t in targets[n]:
        ypos[t] = y; y -= slot
    y -= 0.6 * slot
REGX0, REGW, REGH = 0.05, 1.0, 0.30
TX = 1.64                                 # left edge of target gene names (1.78 before the 9-in cap)
FX = TX + 0.6                             # left edge of function text; wrapped at 22 so none runs past two lines or into D
for n in order:
    col = style.REG[n]
    ts = targets[n]; yc = np.mean([ypos[t] for t in ts])
    axB.add_patch(FancyBboxPatch((REGX0, yc - REGH / 2), REGW, REGH, boxstyle="round,pad=0,rounding_size=0.06",
                                 fc=col, ec=col, lw=0.8, zorder=3))
    axB.text(REGX0 + REGW / 2, yc, n, ha="center", va="center", fontsize=8, weight="bold", color="white", zorder=4)
    for t in ts:
        solid = edges[(n, t)] == {True}
        x0, y0, x1, y1 = REGX0 + REGW, yc, TX - 0.07, ypos[t]
        mx = (x0 + x1) / 2
        path = Path([(x0, y0), (mx, y0), (mx, y1), (x1 - 0.05, y1)], [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4])
        axB.add_patch(PathPatch(path, fc="none", ec=col, lw=1.1, ls="-" if solid else (0, (3, 1.6)), zorder=2,
                                capstyle="butt"))
        axB.annotate("", xy=(x1, y1), xytext=(x1 - 0.06, y1),
                     arrowprops=dict(arrowstyle="-|>,head_length=0.45,head_width=0.22", color=col, lw=1.1,
                                     shrinkA=0, shrinkB=0), zorder=3)
        axB.text(TX, y1, t, ha="left", va="center", fontsize=8.5, style="italic", weight="bold", color=INK)
        axB.text(FX, y1, "\n".join(textwrap.wrap(func[t], 22, break_on_hyphens=False)), ha="left", va="center", fontsize=8,
                 color=INK, linespacing=1.15)
        drawn["edges"].append((n, t, "solid" if solid else "dashed"))
assert all(len(textwrap.wrap(func[t], 22, break_on_hyphens=False)) <= 2 for n in order for t in targets[n])
# key: solid vs dashed
ky = 0.36
for i, (ls, txt) in enumerate(((("-"), "reported activation (TRRUST v2)"),
                                ((0, (3, 1.6)), "indirect downstream readout"))):
    kx = 0.10; ky_i = ky - i * 0.2
    axB.add_line(Line2D([kx, kx + 0.32], [ky_i, ky_i], color=INK, lw=1.1, ls=ls))
    axB.text(kx + 0.40, ky_i, txt, ha="left", va="center", fontsize=8, color=INK)

save(fig, os.path.join(HERE, "Figure 7"))   #: Figure 6 -> 7

# ================================================================== verification (prints; no figure changes)
print("== verification")
# (1) edges drawn == sheet relationships, grouped as the sheet's panels; and == current B(i)
sheet_rel = {(node_of(r), r["Target"], "solid" if is_direct(r) else "dashed") for r in evid}
print("(1) edges drawn:", len(drawn["edges"]), " sheet rows:", len(evid), " sheet edges after AP-1 grouping:",
      len(sheet_rel), " equal:", set(drawn["edges"]) == sheet_rel)
apc = {(r["Regulator"], r["Target"]) for r in evid if r["Panel"] == "6C"}
print("    6C rows (merged into the AP-1 node):", sorted(apc))
print('    (draft-SVG comparisons skipped: the draft is no longer on disk)')
# (3) points plotted == (exact); bars == logFC (its 4-sig-fig rounding); stars == q < 0.05
ref = {}
with open(AUC) as fh:
    for r in csv.DictReader(fh):
        if r["cell_filter"] in (">=500 genes", "mtRNA <= 10%"):
            ref[(r["gene"], r["condition"], r["sample"][-1].upper())] = float(r["log2fc_vs_mean_of_own_mock_samples"])
ref.update(DMREF)                                                            # expt 1: depth-matched
mism = sum(y != ref[(g, c, rep)] for g, c, rep, y in drawn["points"])
n_exp = sum(1 for (g, c, _) in ref if g in CF_GENES and c in ORDER)
print("(3) points drawn:", len(drawn["points"]), " RC47 rows for displayed genes/conditions:", n_exp,
      " mismatches:", mism, " samples per condition:", {c: len(samples[("PTGS2", c)]) for c in ORDER})
assert mism == 0 and len(drawn["points"]) == n_exp
dbar = max(abs(m - modt[(g, c)]) / max(abs(modt[(g, c)]), 1e-9) for g, c, m in drawn["bars"] if (g, c) in modt)
mock0 = max(abs(m) for g, c, m in drawn["bars"] if c in ("Mock", M1))
print("    bars vs RC49 / RG65 logFC: max relative diff %.1e; mock bars max |mean| %.1e" % (dbar, mock0)); assert dbar < 2e-3 and mock0 < 1e-3
want = sorted(k for k, q in qnew.items() if q < 0.05); got = sorted(drawn["stars"])
print("    stars drawn %d == RC49 / RG65 q < 0.05: %s; largest q %.1e" % (len(got), got == want, max(qnew.values()))); assert got == want
print("    bars (mean of plotted samples):", {(g, c): round(m, 3) for g, c, m in drawn["bars"] if c in (M1, "6 h")})
# (4) cell counts in A
print("(4) cells per condition in A:", {c: sorted(v) for c, v in ncell.items()},
      " Expt 1 mock by sample:", {r: repm.count(r) for r in sorted(set(repm))}, "(a + c used)",
      " 6 h by sample:", {r: rep6.count(r) for r in sorted(set(rep6))})
print("    Expt 1 mock colour:", COND[M1])
