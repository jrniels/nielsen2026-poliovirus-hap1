#!/usr/bin/env python3
"""Figure 5 at 8 pt (author 11-20 15:35: every figure to 8 pt before tonight's cut). 2026-11-20.
Same content and values as the placed page (figure work/fig5 panels/fig5_panels.py, which this copies for the data; that
script reproduces the placed PDFs word for word, run first as the positive control). Changes: every text >= 8 pt; page
7.0 in wide (was 7.38 after a tight crop); box and header subtitles wrapped to two lines; C's x labels angled; log2 without
a subscript. Two versions as before: 'official' and 'auc' (the AUC variant, not official).
Usage: build_fig5.py official|auc <craig csv> <auc tsv> <Table S2 xlsx>
Writes 'Figure 5.{pdf,svg,png}' or 'Figure 5 - AUC variant.{pdf,svg,png}' beside this script.
"""
import sys, csv, math, os, re, collections
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "supp 8pt 20261120"))
import numpy as np, openpyxl
from supp8 import page, banner, letter, save, it, plt
import matplotlib
from matplotlib.patches import Circle, FancyBboxPatch
from scipy import optimize, stats
HERE = os.path.dirname(os.path.abspath(__file__))

ver, craig_csv, auc_tsv, s2_xlsx = sys.argv[1:5]
CLS = ["1", "2A", "2B", "3"]
CCOL = {"1": "#2c6fa0", "2A": "#d0742b", "2B": "#7b52a3", "3": "#3b8a55"}
DESC = {"1": "no detected time\ndifference", "2A": "rises at both\nsteps", "2B": "other changing\nprofiles", "3": "first significant\nat 60+30"}
X = [0, 1, 2, 3]; XL = ["Mock", "60", "60+30", "60+60"]
IEG = ["FOS", "JUN", "EGR1", "IER2"]; IMARK = {"FOS": "o", "JUN": "s", "EGR1": "^", "IER2": "D"}

genes = {}
if ver == "official":
    for r in csv.DictReader(open(craig_csv)):
        f = lambda k: float(r[k])
        lf = [0.0] + [f(f"{k}_vs_mock_log2FoldChange") for k in ("60", "60plus30", "60plus60")]
        lo = [0.0] + [f(f"{k}_vs_mock_log2FC_CI95_low") for k in ("60", "60plus30", "60plus60")]
        hi = [0.0] + [f(f"{k}_vs_mock_log2FC_CI95_high") for k in ("60", "60plus30", "60plus60")]
        genes[r["gene"]] = (r["figure5_class"], lf, lo, hi)
    TOP = [("36,601 host\nfeatures", "11,959 cells;\n4 conditions"), ("8 pseudobulks", "2 replicates\nper condition"),
           ("22,896 genes\nmodeled", "≥ 10 counts;\nPyDESeq2"), ("6 comparisons", "Wald test;\nBH q < 0.05")]
    setname, ylab = "Temporal classes", "fitted log2 fold change vs mock"
else:
    pool = int(re.search(r"pool=(\d+)", open(auc_tsv).readline()).group(1))
    for r in csv.DictReader((l for l in open(auc_tsv) if not l.startswith("#")), delimiter="\t"):
        if not r["auc_class"]: continue
        se, df = float(r["se_contrast"]), float(r["df_moderated"]); tq = stats.t.ppf(0.975, df)
        lf = [0.0] + [float(r[f"lfc_{k}_vs_mock"]) for k in ("60", "60+30", "60+60")]
        genes[r["gene"]] = (r["auc_class"], lf, [0.0] + [v - tq * se for v in lf[1:]], [0.0] + [v + tq * se for v in lf[1:]])
    TOP = [("18,902 genes", "protein-coding;\n11,959 cells"), ("8 per-sample\nAUCs", "per 1,000 cells;\n2 replicates"),
           (f"{pool:,} genes\ntested", "mean AUC/1,000\ncells ≥ 10"), ("6 comparisons", "moderated t;\nBH q < 0.05")]
    setname, ylab = "Temporal classes (AUC)", "log2 fold change vs mock\n(AUC per 1,000 cells)"
by = collections.defaultdict(list)
for g, v in genes.items(): by[v[0]].append(g)
REP = {"1": "EGR2", "2A": "PIM1", "2B": "FA2H", "3": "TXNIP"}
for c in CLS: assert REP[c] in by[c], (c, REP[c])
ws = openpyxl.load_workbook(s2_xlsx, read_only=True, data_only=True)["AUC comparison"]
auc141 = {r[0] for r in list(ws.iter_rows(values_only=True))[5:] if r[0] and r[3] == "AUC induced"}
assert len(auc141) == 141, len(auc141)
A = set(genes); B = auc141; nA, nB, nAB = len(A - B), len(B - A), len(A & B)
EXPECT = {"official": ({"1": 398, "2A": 150, "2B": 116, "3": 389}, (941, 112, 29)),
          "auc": ({"1": 467, "2A": 223, "2B": 193, "3": 465}, (1220, 128, 13))}[ver]
assert {c: len(by[c]) for c in CLS} == EXPECT[0] and (nA, nAB, nB) == EXPECT[1]     # the placed page's numbers

H = 5.25
fig, ax_in = page(H)
banner(fig, H, "Figure 5, DESeq2 classes (superseded by the AUC version)" if ver == "official" else
       "Figure 5 · A temporally resolved single-cell analysis of PV-induced gene expression")   # legend title; AUC is Fig 5
# ---- A: one line of boxes, in inches
axA = ax_in(0, 0, 7.0, H); axA.axis("off"); axA.set_xlim(0, 7.0); axA.set_ylim(0, H)
BW, BH, GAP, AX0, YB = 0.86, 0.66, 0.15, 0.3, H - 0.95
steps = TOP + [(f"{len(A):,} genes", "above mock at\n60+30 and 60+60")]
centres = [AX0 + BW / 2 + i * (BW + GAP) for i in range(len(steps))]
for i, ((h_, s_), x) in enumerate(zip(steps, centres)):
    last = i == len(steps) - 1
    axA.add_patch(FancyBboxPatch((x - BW / 2, YB - BH / 2), BW, BH, boxstyle="round,pad=0.01,rounding_size=0.05",
                                 fc="#e9f2ea" if last else "#eef3f8", ec="#9cbfa3" if last else "#9fb6cc", lw=0.6))
    axA.text(x, YB + 0.15, h_, ha="center", va="center", fontsize=8, weight="bold", color="0.1", linespacing=1.0)
    axA.text(x, YB - 0.17, s_, ha="center", va="center", fontsize=8, color="0.3", linespacing=1.0)
    if i:
        axA.annotate("", (x - BW / 2, YB), (centres[i - 1] + BW / 2, YB), arrowprops=dict(arrowstyle="-|>", lw=0.6, color="0.4", mutation_scale=6))
letter(fig, H, "A", 0.06, H - 0.4)

# ---- B: area-proportional Venn, right of the boxes
bx0 = centres[-1] + BW / 2 + 0.2
axB = ax_in(bx0, YB - 0.95, 6.95 - bx0, 1.6)
axB.set_aspect("equal"); axB.axis("off")
rA, rB = math.sqrt(len(A) / math.pi), math.sqrt(len(B) / math.pi)
def lens(d):
    if d >= rA + rB: return 0.0
    if d <= abs(rA - rB): return math.pi * min(rA, rB) ** 2
    a = rA**2 * math.acos((d*d + rA*rA - rB*rB) / (2*d*rA)); b = rB**2 * math.acos((d*d + rB*rB - rA*rA) / (2*d*rB))
    return a + b - 0.5 * math.sqrt((-d+rA+rB)*(d+rA-rB)*(d-rA+rB)*(d+rA+rB))
dd = optimize.brentq(lambda d: lens(d) - nAB, abs(rA - rB) + 1e-9, rA + rB - 1e-9)
axB.add_patch(Circle((0, 0), rA, fc="#dde7f0", ec="0.35", lw=0.7))
axB.add_patch(Circle((dd, 0), rB, fc="#f3d3b8", ec="#c05a2b", lw=0.8, alpha=0.9))
axB.text(-rA * 0.35, 0, f"{nA:,}", ha="center", va="center", fontsize=9, weight="bold")
axB.text(dd - rB * 0.05, 0, f"{nAB}", ha="center", va="center", fontsize=8, weight="bold")
axB.text(dd + rB * 1.25, 0, f"{nB}", ha="left", va="center", fontsize=8)
axB.text(0, rA * 1.1, f"{setname}:\n{len(A):,}", ha="center", va="bottom", fontsize=8, color="0.2", linespacing=1.0)
axB.text(0, -rA * 1.1, f"AUC-induced genes,\nFig 3: {len(B)}", ha="center", va="top", fontsize=8, color="#c05a2b", linespacing=1.0)
axB.set_xlim(-rA * 1.9, rA * 1.9); axB.set_ylim(-rA * 1.75, rA * 1.75)
letter(fig, H, "B", bx0 - 0.15, H - 0.4)

# ---- C: five panels with class boxes as headers
PW, PWI, PG, PX0, PY0, PH = 0.98, 1.3, 0.25, 0.56, 0.78, 1.65      # the IEG panel is wider: its gene labels sit inside it
axes = [ax_in(PX0 + k * (PW + PG), PY0, PWI if k == 4 else PW, PH) for k in range(5)]
assert PX0 + 4 * PW + PWI + 4 * PG < 6.85
def header(ax, title, sub, ec, hc):
    p = ax.get_position(); x0, x1 = p.x0 * 7.0, p.x1 * 7.0; y = p.y1 * H + 0.08
    axA.add_patch(FancyBboxPatch((x0 - 0.03, y), (x1 - x0) + 0.06, 0.48, boxstyle="round,pad=0.01,rounding_size=0.04",
                                 fc="white", ec=ec, lw=0.7))
    axA.text((x0 + x1) / 2, y + 0.37, title, ha="center", va="center", fontsize=8, weight="bold", color=hc)
    axA.text((x0 + x1) / 2, y + 0.15, sub, ha="center", va="center", fontsize=8, color="0.3", linespacing=1.0)
    return (x0 + x1) / 2, y + 0.48
for k, c in enumerate(CLS):
    ax = axes[k]; Lm = np.array([genes[g][1] for g in by[c]])
    for row in Lm: ax.plot(X, row, color="0.78", lw=0.3, alpha=0.35, zorder=1)
    ax.plot(X, np.median(Lm, axis=0), color="0.15", lw=1.2, zorder=3)
    g = REP[c]; lf, lo, hi = map(np.array, genes[g][1:])
    ax.errorbar(X, lf, yerr=[lf - lo, hi - lf], color=CCOL[c], lw=1.1, marker="o", ms=2.8, capsize=1.5, elinewidth=0.7, zorder=4)
    ax.text(0.04, 0.98, it(g), transform=ax.transAxes, va="top", fontsize=8.5, color=CCOL[c])
    lim = np.percentile(np.abs(Lm), 99.5); ax.set_ylim(min(-0.4, -lim * 0.4), max(lim, hi.max()) * 1.12)
axI = axes[4]
for g in IEG:
    c, lf, lo, hi = genes[g][0], *map(np.array, genes[g][1:])
    axI.errorbar(X, lf, yerr=[lf - lo, hi - lf], color=CCOL[c], lw=1.0, marker=IMARK[g], ms=3.0, capsize=1.3, elinewidth=0.6, zorder=3)
axI.set_ylim(min(-0.4, min(min(genes[g][2]) for g in IEG) - 0.2), max(max(genes[g][3]) for g in IEG) * 1.1)
fig.canvas.draw()
ylo, yhi = axI.get_ylim(); step = (yhi - ylo) * 0.105
axI.spines['bottom'].set_bounds(-0.3, 3.3)          # one 8 pt line in data units, so labels never touch
ends = sorted((genes[g][1][3], g) for g in IEG); last = -1e9; yl = {}
for yv, g in ends: yv = max(yv, last + step); yl[g] = yv; last = yv
for g in IEG:
    axI.text(3.22, yl[g], it(g) + f" ({genes[g][0]})", fontsize=8, va="center", ha="left", color=CCOL[genes[g][0]])
for k, ax in enumerate(axes):
    ax.axhline(0, color="0.4", lw=0.5, ls=":")
    ax.set_xticks(X); ax.set_xticklabels(XL, rotation=40, ha="right", rotation_mode="anchor")
    ax.set_xlim(-0.3, 4.75 if ax is axI else 3.3)          # the IEG panel keeps room inside for its gene labels
from matplotlib.ticker import MultipleLocator
for ax in axes:                                    # whole-number ticks keep labels short beside the narrow gaps
    lo_, hi_ = ax.get_ylim(); ax.yaxis.set_major_locator(MultipleLocator(1 if hi_ - lo_ >= 2 else 0.5))
axes[0].set_ylabel(ylab)
heads = [header(axes[k], f"Class {c}, n = {len(by[c])}", DESC[c], CCOL[c], CCOL[c]) for k, c in enumerate(CLS)]
header(axI, "Immediate early", "genes (class)", "0.45", "0.15")
for hx, hy in heads:
    axA.add_patch(matplotlib.patches.FancyArrowPatch((centres[-1], YB - BH / 2), (hx, hy), arrowstyle="-|>", mutation_scale=6,
                                                     lw=0.6, color="0.45"))
axA.text(3.5, 0.12, "gray: every gene in the class · black: class median · color: representative gene, 95% CI",
         ha="center", va="bottom", fontsize=8, color="0.35")
letter(fig, H, "C", 0.06, PY0 + PH + 0.08 + 0.48 + 0.22)
stem = "Figure 5" + (" - DESeq2 classes" if ver == "official" else "")     # author 11-20: the AUC version is Figure 5
save(fig, os.path.join(HERE, stem))
print(ver, {c: len(by[c]) for c in CLS}, "reps", REP, "venn", nA, nAB, nB, "IEG classes", {g: genes[g][0] for g in IEG})
