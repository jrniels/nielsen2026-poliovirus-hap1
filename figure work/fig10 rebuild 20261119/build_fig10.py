#!/usr/bin/env python3
"""Figure 10 rebuilt for collaborator's review (brief claude/figs-9-10-rebuild-2026-11-19.md). 2026-11-19.

author, 11-19: one page -- A, clustered B and a PCA; the old C-D (median responses) move to a supplement
(build_fig10_cd_supplement.py). Text >= 8 pt at print size. Construct names are ours (transfection control /
replicon / infectious virus;,), never the library IDs' internal names.
r3: no leading zeros; A's two tables built alike (bold group title, then column names); the PCA's
outlines are smoothed ovals that bend round 11 WT (blob; r4, author 22:06: "points should not be enclosed in two...
i prefer the bean option"); every point inside its own outline and outside the other's (checked). No ellipse round the
supernatant points can leave 11 WT out (radius 1.01 on the smallest one); --ellipses still draws that version; the old C-D now live in S7 (figure work/s7 bulk 20261119/build_s7.py).
/: new preparation names (A, C's key), numbers bold beside names, a vertical bar left of
the recipient columns; B's and C's standalone numbers stay regular.
r2: groups renamed -- "stock treatment" (01, 11) and "PV + serum (ref.)" (02); preparation numbers between
the recipient strip and the heatmap, "preparation" under "recipient"; 90 min stated in B's and C's titles; the PCA
traces the stock-treatment points (02 inside, still a star) and the supernatant-transfer points with padded hulls, which
must not overlap (checked); white space used -- A's two tables stacked in the left column above C, B full height on the
right, everything enlarged rather than new content added.
  A the 11 preparations, numbered as before; where each was made and which recipient cells received it
  B the external immediate-early panel (40 genes) x the 18 preparation-by-recipient lysates at 90 min. Genes clustered
     over all 18 (Euclidean distance, average linkage, optimal leaf order; scipy). r5: columns clustered
     the same way but within each group -- stock treatment, supernatant transfer -- with the groups kept apart by design,
     because among the supernatants the column tree mostly follows noise (preparation_distance_check.py: any two
     supernatant lysates differ by a median 1.7x the noise-only distance; stock vs supernatant 2.9x). Recipient strip.
     r6: the gene tree moved to the left, beside the gene names.
     collaborator's 11-19 version is not clustered: its rows are alphabetical (build_ieg_figures.py: genes=sorted(R.index))
     and its columns in preparation order.
  C PCA of the same 40 x 18 matrix: lysates as points, genes centred, not scaled (one unit, log2)
Values: current/Figure 10/data curated for craig/full expression matrix/..., sheet 'corrected log2(CPM+1)'. Response =
mean of a lysate's sequencing copies minus the mean of the two untreated libraries of the same recipient genotype.
Check, before drawing: every response equals figure work/fig10-rebuild-data.json (the 11-10 Figure 10's values) to
1e-9. Gates after drawing: every vector font size >= 8 pt; no internal construct name in the vector; no ink at the page edge;
the two traced PCA boundaries do not overlap.
Writes Figure 10 rebuild.{pdf,svg,png} and Figure 10 rebuild - values.csv (B's matrix in drawn order, the PCA scores
and loadings) beside this script.
"""
import os, re, json, sys
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon
from matplotlib.path import Path
from scipy.cluster.hierarchy import linkage, dendrogram
from scipy.spatial import ConvexHull
from adjustText import adjust_text

HERE = os.path.dirname(os.path.abspath(__file__))
MS = os.path.dirname(os.path.dirname(HERE))
_MD = os.path.join(MS, "current", "Figure 11", "data curated for craig", "full expression matrix")   #: renumbered name or the old one
_MH = [os.path.join(_MD, n) for n in ("Figure 11 - full expression matrix, raw and corrected.xlsx",
                                      "Figure 10 - full expression matrix, raw and corrected.xlsx") if os.path.exists(os.path.join(_MD, n))]
assert len(_MH) == 1, _MH
MAT = _MH[0]
JS = os.path.join(MS, "figure work", "fig10-rebuild-data.json")
plt.rcParams.update({
    "font.family": "Arial", "font.size": 8, "axes.labelsize": 8.5, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "legend.fontsize": 8, "axes.linewidth": 0.7, "xtick.major.width": 0.7, "ytick.major.width": 0.7,
    "xtick.major.size": 3, "ytick.major.size": 3, "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42, "svg.fonttype": "none", "mathtext.fontset": "custom", "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold", "mathtext.sf": "Arial:italic", "mathtext.cal": "Arial",
    "mathtext.default": "regular"})
def it(g):
    return "$" + re.sub(r"([0-9]+)", r"}\\mathsf{\1}\\it{", r"\it{%s}" % g).replace(r"\it{}", "") + "$"
WT, KO = "black", "#D55E00"
CMAP = LinearSegmentedColormap.from_list("effect", ["#11B2DE", "#FFFFFF", "#EE7B9C"])      # the manuscript's effect scale
LIM = 3.0
REF, STOCK, SUPE = "PV + serum (ref.)", "stock treatment", "supernatant transfer"
# preparation number -> (group, name, made in); our construct names
#: new names; 11 is not in author's list and keeps its label
PREP = {1: (REF, "PV-WT, MOI = 1 (+ serum)", "HeLa"),       # 1 and 2 swapped (collaborator via author 11-30): + serum is 1
        2: (STOCK, "PV-WT, MOI = 1", "HeLa"),
        11: (STOCK, "HeLa mock virus stock", "HeLa"),           # author 12-02 20:25 (was "mock virus stock (untreated-cell lysate)")
        3: (SUPE, "PV-WT, MOI = 10", "WT"), 4: (SUPE, "PV-WT, MOI = 10", "PVR KO"),
        5: (SUPE, "transfected GFP/RFP control", "WT"), 6: (SUPE, "transfected GFP/RFP control", "PVR KO"),
        7: (SUPE, "transfected PV replicon", "WT"), 8: (SUPE, "transfected PV replicon", "PVR KO"),
        9: (SUPE, "transfected PV RNA", "WT"), 10: (SUPE, "transfected PV RNA", "PVR KO")}
BOLDN = lambda p, name: r"$\mathbf{%s}$ %s" % (p, name)        #: number bold, name regular, wherever they stand together
GMK = {REF: "*", STOCK: "s", SUPE: "o"}
HULL = {STOCK: [1, 2, 11], SUPE: [3, 4, 5, 6, 7, 8, 9, 10]}    # author: the + serum reference (now 1) sits inside the stock-treatment trace

# ------------------------------------------------------------------ values
D = json.load(open(JS)); P = D["panels"]["nhlbi"]; GENES = P["genes"]; COLS = D["cols"]
SWAP12 = {1: 2, 2: 1}                                         # (11-30): the JSON keeps the old numbers; shown swapped
for col in COLS: col["prep"] = SWAP12.get(col["prep"], col["prep"])
assert {c["lysate"]: c["prep"] for c in COLS}["WT_HAP1_infection_plus_serum_90"] == 1 and \
       {c["lysate"]: c["prep"] for c in COLS}["WT_HAP1_infection_no_serum_90"] == 2
c = pd.read_excel(MAT, sheet_name="corrected log2(CPM+1)").drop_duplicates("gene_name").set_index("gene_name")
R = pd.DataFrame(index=GENES, dtype=float)
for col in COLS:
    L = col["lysate"]; copies = [k for k in c.columns if k in (L, L + "b", L + "c")]
    ref = ["%s_HAP1_untreated_%s" % (col["recip"], s) for s in "ab"]
    R[L] = c.loc[GENES, copies].astype(float).mean(axis=1) - c.loc[GENES, ref].astype(float).mean(axis=1)
dev = max(abs(R.at[g, col["lysate"]] - P["heat"][g][col["lysate"]]) for g in GENES for col in COLS)
assert dev < 1e-9, dev
print("check: 40 x 18 responses equal fig10-rebuild-data.json (max |diff| %.1e); range %.2f to %.2f (scale saturates at +/-%g)"
      % (dev, R.values.min(), R.values.max(), LIM))
LAB = {col["lysate"]: "%d" % col["prep"] for col in COLS}       # no leading zeros
REC = {col["lysate"]: col["recip"] for col in COLS}
PRP = {col["lysate"]: col["prep"] for col in COLS}

# ------------------------------------------------------------------ clustering, PCA
Zr = linkage(R.values, "average", metric="euclidean", optimal_ordering=True)
X = R.values.T - R.values.T.mean(axis=0)                     # lysates x genes, genes centred
U, Sv, Vt = np.linalg.svd(X, full_matrices=False)
ve = Sv ** 2 / (Sv ** 2).sum(); scores = U * Sv
if Vt[0].sum() < 0: Vt[0] *= -1; scores[:, 0] *= -1          # PC1 points the way most genes rise
print("PCA: PC1 %.0f%%, PC2 %.0f%%, PC3 %.0f%%" % tuple(100 * ve[:3]))
load = pd.DataFrame(Vt[:2].T, index=GENES, columns=["PC1", "PC2"])
print("PC1 loadings, top 6:", ", ".join("%s %.2f" % (g, v) for g, v in load.PC1.sort_values(ascending=False).head(6).items()))

# ------------------------------------------------------------------ page
W, H = 7.0, 8.25                                 # (12-04): +0.50 in so B's colour bar sits under the heat map (was 7.75)
fig = plt.figure(figsize=(W, H))
def ax_in(x, y, w, h):                          # inches from the bottom left
    return fig.add_axes([x / W, y / H, w / W, h / H])
def letter(x, y, s):
    fig.text(x / W, y / H, s, fontsize=12, fontweight="bold", va="baseline", ha="left")
fig.text(0.1 / W, (H - 0.1) / H, "Figure 11 · Multiple preparations evoke early RNA responses in PVR WT and KO cells",
         fontsize=10, fontweight="bold", va="top")
TOP = H - 0.62                                   # baseline of the panel letters A and B

# ---- A: left column, two stacked tables
letter(0.08, TOP, "A")
LH = 0.16                                        # line height, in
XA = 0.12                                        # table origin (inches from the page's left)
XP, XD, XR = XA + 0.27, XA + 0.27, XA + 0.81     # name columns: stock preparation; donor; donor cells received
_rr = fig.canvas.get_renderer()
def _w(s_, **k):
    t_ = fig.text(0, 0, s_, fontsize=8, **k); w_ = t_.get_window_extent(_rr).width / fig.dpi; t_.remove(); return w_
NAME_END = max([XP + _w(PREP[p][1].split(" (untreated")[0]) for p in (1, 2, 11)] +
               [XR + _w(PREP[p][1]) for p in PREP if PREP[p][0] == SUPE] +
               [XA + _w("stock treatment (made in HeLa)", fontweight="bold"),
                XA + _w("supernatant transfer (from HAP1 donors)", fontweight="bold")])
XBAR = NAME_END + 0.08                           #: a vertical bar left of the recipient columns
XW, XK = XBAR + 0.17, XBAR + 0.45                # WT and KO mark columns
assert XK + 0.12 <= 3.02, ("A's table runs into B", XK + 0.12)
ya = TOP - 0.2                                   # running baseline, in from the bottom (a line below the letter, r3)
def T(x, y, s, **k):
    fig.text(x / W, y / H, s, va="baseline", **k)
def rule(y, x0=XA, x1=XK + 0.12):
    fig.add_artist(Line2D([x0 / W, x1 / W], [(y - 0.05) / H] * 2, color="black", lw=0.5))
def marks(p, y):
    got = {REC[l] for l in PRP if PRP[l] == p}
    for xx, r, colr in ((XW, "WT", WT), (XK, "KO", KO)):
        if r in got:
            fig.add_artist(plt.Rectangle(((xx - 0.045) / W, (y + 0.005) / H), 0.09 / W, 0.09 / H, color=colr,
                                         transform=fig.transFigure))
        else:
            T(xx, y, "–", ha="center", color="0.5")
def table(title, heads, rows, first=False):
    """r3: both tables built the same way -- a bold title naming the group, then column names, then rows."""
    global ya
    T(XA, ya, title, fontweight="bold")
    if first: T((XW + XK) / 2, ya, "recipient", ha="center", color="0.3")
    ya -= LH
    for x, h in heads + [(XW, "WT"), (XK, "KO")]:
        T(x, ya, h, color="0.3", ha="center" if h in ("WT", "KO") else "left")
    rule(ya); ya -= LH + 0.03
    for p, cells in rows:
        T(XA, ya, "%d" % p, fontweight="bold"); marks(p, ya)          #: numbers bold
        for x, txt in cells:
            if " (untreated" in txt:
                a_, b_ = txt.split(" (")
                T(x, ya, a_); ya -= LH; T(x, ya, "(" + b_, color="0.25")
            else:
                T(x, ya, txt)
        ya -= LH
Y_BAR_TOP = ya + 0.13
table("stock treatment (made in HeLa)", [(XP, "preparation")], [(p, [(XP, PREP[p][1])]) for p in (1, 2, 11)], first=True)
ya -= 0.1
table("supernatant transfer (from HAP1 donors)", [(XD, "donor"), (XR, "donor cells received")],
      [(p, [(XD, PREP[p][2]), (XR, PREP[p][1])]) for p, v in PREP.items() if v[0] == SUPE])
A_BOTTOM = ya + LH - 0.05
fig.add_artist(Line2D([XBAR / W] * 2, [(A_BOTTOM - 0.02) / H, Y_BAR_TOP / H], color="black", lw=0.8))   #
print("A ends %.2f in from the bottom" % A_BOTTOM)

# ---- B: right column, full height. r5: columns clustered within each group, the groups kept apart by design
XG = 4.12                                        # heatmap's left edge; gene labels, then the gene tree, to its left (r6)
CW = 0.148; PITCH = 0.152; GAPB = 0.09           # column width, row pitch, gap between the two groups (in)
BLOCKS = [(STOCK, [l for l in R.columns if PRP[l] in HULL[STOCK]]), (SUPE, [l for l in R.columns if PRP[l] in HULL[SUPE]])]
hb = PITCH * len(GENES)
letter(3.05, TOP, "B")
T(3.32, TOP, "response at 90 min, 40-gene immediate-early panel", fontsize=9)
yg = TOP - 0.21                                  # group labels
yd_top = yg - 0.05
ys = yd_top - 0.34 - 0.13                        # recipient strip
yn = ys - 0.04                                   # number row baseline is just below the strip
yh_top = ys - 0.22                               # heatmap top
co, xb, axBs = [], XG, []
for g, cols in BLOCKS:
    Zb = linkage(R[cols].values.T, "average", metric="euclidean", optimal_ordering=True)
    w = CW * len(cols)
    axDc = ax_in(xb, yd_top - 0.34, w, 0.34)
    db = dendrogram(Zb, ax=axDc, no_labels=True, color_threshold=0, above_threshold_color="black"); axDc.axis("off")
    for l in axDc.collections: l.set_linewidth(0.6)
    axDc.set_xlim(0, 10 * len(cols))
    cb_ = [cols[i] for i in db["leaves"]]; co += cb_
    T(xb, yg, g, style="italic", color="0.3")
    axS = ax_in(xb, ys, w, 0.11)
    axS.imshow([[0 if REC[l] == "WT" else 1 for l in cb_]], aspect="auto",
               cmap=LinearSegmentedColormap.from_list("r", [WT, KO]), vmin=0, vmax=1, interpolation="none")
    axS.set_xticks([]); axS.set_yticks([])
    for s in axS.spines.values(): s.set_visible(False)
    for j, l in enumerate(cb_):
        T(xb + CW * (j + 0.5), yn - 0.135, LAB[l], ha="center")
    axBs.append((ax_in(xb, yh_top - hb, w, hb), cb_))
    xb += w + GAPB
wb = xb - GAPB - XG
T(XG - 0.06, ys + 0.015, "recipient", ha="right")
T(XG - 0.06, yn - 0.135, "preparation", ha="right")
axDr = ax_in(XG - 0.62 - 0.38, yh_top - hb, 0.38, hb)    # r6: gene tree on the gene names' side
dr = dendrogram(Zr, ax=axDr, orientation="left", no_labels=True, color_threshold=0, above_threshold_color="black")
axDr.axis("off")
for l in axDr.collections: l.set_linewidth(0.6)
axDr.set_ylim(0, 10 * len(GENES))
ro = [GENES[i] for i in dr["leaves"]][::-1]
assert sorted(co) == sorted(R.columns) and len(co) == len(R.columns)
for k, (axB, cb_) in enumerate(axBs):
    # interpolation "none" (12-02, author): the native genes x columns array goes into the PDF; "nearest" had resampled it to the
    # 100-dpi default, giving uneven 15/16-px cells
    im = axB.imshow(R.loc[ro, cb_].values, aspect="auto", cmap=CMAP, vmin=-LIM, vmax=LIM, interpolation="none")
    assert im.get_array().shape == (len(ro), len(cb_))
    axB.set_xticks([]); axB.tick_params(length=0, pad=2)
    if k == 0:
        axB.set_yticks(range(len(ro))); axB.set_yticklabels([it(g) for g in ro])
    else:
        axB.set_yticks([])
    for s in axB.spines.values(): s.set_visible(False)
print("B columns:", " | ".join(" ".join("%s%s" % (LAB[l], "w" if REC[l] == "WT" else "k") for l in cb_) for _, cb_ in axBs))
B_BOTTOM = yh_top - hb

# ---- C: PCA, left column under A
xc, wc = 0.62, 2.1
yc_top = A_BOTTOM - 0.42
letter(0.08, yc_top + 0.1, "C")
T(0.35, yc_top + 0.1, "PCA of B (90 min)", fontsize=9)
axC = ax_in(xc, yc_top - wc, wc, wc)
pad = 0.13 * np.ptp(scores[:, 0]); xl = (scores[:, 0].min() - pad, scores[:, 0].max() + pad)
pad = 0.20 * np.ptp(scores[:, 1]); yl = (scores[:, 1].min() - pad, scores[:, 1].max() + pad)
axC.set_xlim(*xl); axC.set_ylim(*yl)
from scipy.ndimage import gaussian_filter
from scipy.sparse.csgraph import minimum_spanning_tree
from scipy.spatial.distance import squareform, pdist
def frac(idx):
    return np.c_[(scores[idx, 0] - xl[0]) / np.ptp(xl), (scores[idx, 1] - yl[0]) / np.ptp(yl)]
NG = 500
gx, gy = np.meshgrid(np.linspace(-0.2, 1.2, NG), np.linspace(-0.2, 1.2, NG)); G2 = np.c_[gx.ravel(), gy.ravel()]
def blob(idx, r, sigma, convex):
    """r3. A true ellipse cannot do it
    here: 11 WT sits on the edge of even the smallest ellipse around the supernatant points (radius 1.01), so any
    oval drawn round them takes in a stock-treatment point. Instead: the region within r of the group (its convex hull
    for stock treatment; its points joined along their minimum spanning tree for supernatant transfer), smoothed with a
    Gaussian of sigma (axes fraction) and cut at half height -- an oval or bean that bends round 11 WT."""
    pts = frac(idx)
    if convex:
        v = pts[ConvexHull(pts).vertices]
        segs = [(v[k], v[(k + 1) % len(v)]) for k in range(len(v))]
    else:
        mst = minimum_spanning_tree(squareform(pdist(pts))).tocoo()
        segs = [(pts[i], pts[j]) for i, j in zip(mst.row, mst.col)]
    d = np.full(len(G2), np.inf)
    for a, b in segs:
        t = np.clip(((G2 - a) @ (b - a)) / ((b - a) @ (b - a)), 0, 1)
        d = np.minimum(d, np.linalg.norm(G2 - (a + t[:, None] * (b - a)), axis=1))
    if convex:
        d[Path(v).contains_points(G2)] = 0
    return gaussian_filter((d <= r).astype(float).reshape(NG, NG), sigma * NG / 1.4)
ELL = "--ellipses" in sys.argv                   # r4: the bean outlines are the figure; ellipses only on request
def mvee(idx, pad=0.03):
    P_ = frac(idx).T; d, n = P_.shape; Q = np.vstack([P_, np.ones(n)]); u = np.full(n, 1 / n)
    for _ in range(5000):
        X_ = Q @ np.diag(u) @ Q.T; M = np.einsum("ij,ji->i", Q.T @ np.linalg.inv(X_), Q)
        j = int(np.argmax(M)); st = (M[j] - d - 1) / ((d + 1) * (M[j] - 1)); nu = (1 - st) * u; nu[j] += st
        if np.linalg.norm(nu - u) < 1e-10: u = nu; break
        u = nu
    mu = P_ @ u; A = np.linalg.inv(P_ @ np.diag(u) @ P_.T - np.outer(mu, mu)) / d
    w, V = np.linalg.eigh(A); a, b = 1 / np.sqrt(w[0]) + pad, 1 / np.sqrt(w[1]) + pad
    q = (G2 - mu) @ V                              # grid in the ellipse's axes
    return np.where((q[:, 0] / a) ** 2 + (q[:, 1] / b) ** 2 <= 1, 1.0, 0.0).reshape(NG, NG)
if ELL:
    BL = {g: mvee([i for i, l in enumerate(R.columns) if PRP[l] in HULL[g]]) for g in (STOCK, SUPE)}
else:
    BL = {STOCK: blob([i for i, l in enumerate(R.columns) if PRP[l] in HULL[STOCK]], 0.10, 0.05, True),
          SUPE: blob([i for i, l in enumerate(R.columns) if PRP[l] in HULL[SUPE]], 0.085, 0.045, False)}
def inside(g, P_):
    ix = np.clip(np.round((P_[:, 0] + 0.2) / 1.4 * (NG - 1)).astype(int), 0, NG - 1)
    iy = np.clip(np.round((P_[:, 1] + 0.2) / 1.4 * (NG - 1)).astype(int), 0, NG - 1)
    return BL[g][iy, ix] >= 0.5
X_, Y_ = gx * np.ptp(xl) + xl[0], gy * np.ptp(yl) + yl[0]
for g in (STOCK, SUPE):
    own = [i for i, l in enumerate(R.columns) if PRP[l] in HULL[g]]; oth = [i for i in range(len(R.columns)) if i not in own]
    assert inside(g, frac(own)).all(), ("a %s point lies outside its outline" % g)
    if ELL:
        print("ellipses: %s oval takes in %s" % (g, [LAB[R.columns[i]] + REC[R.columns[i]] for i, k in zip(oth, inside(g, frac(oth))) if k] or "nothing"))
    else:
        assert not inside(g, frac(oth)).any(), ("another group's point lies inside the %s outline" % g)
    axC.contourf(X_, Y_, BL[g], levels=[0.5, 2], colors=["0.5"], alpha=0.08, zorder=0)
    axC.contour(X_, Y_, BL[g], levels=[0.5], colors=["0.45"], linewidths=0.7, linestyles=[(0, (3, 2))], zorder=1)
ov = ((BL[STOCK] >= 0.5) & (BL[SUPE] >= 0.5))[(gx >= 0) & (gx <= 1) & (gy >= 0) & (gy <= 1)].mean()
print("PCA outlines: every point inside its own group's outline and outside the other's; overlap %.1f%% of the plot" % (100 * ov))
HV = {g: np.c_[gx[BL[g] >= 0.5], gy[BL[g] >= 0.5]] for g in BL}
for i, l in enumerate(R.columns):
    p = PRP[l]; colr = WT if REC[l] == "WT" else KO
    axC.scatter(scores[i, 0], scores[i, 1], marker=GMK[PREP[p][0]], s=60 if p == 1 else 26, color=colr,
                edgecolor="white", lw=0.4, zorder=3)
txt = [axC.text(scores[i, 0], scores[i, 1], LAB[l], color=WT if REC[l] == "WT" else KO, zorder=4)
       for i, l in enumerate(R.columns)]
adjust_text(txt, ax=axC, expand=(1.35, 1.6), arrowprops=dict(arrowstyle="-", color="0.6", lw=0.4))
v = HV[STOCK]; v = v[(v[:, 0] >= 0) & (v[:, 0] <= 1) & (v[:, 1] <= 1)]
axC.text(min(v[:, 0].max(), 0.99), min(v[:, 1].max() + 0.015, 0.97), STOCK, transform=axC.transAxes, ha="right",
         va="bottom" if v[:, 1].max() < 0.95 else "top", color="0.3", style="italic")
axC.text(0.02, 0.02, SUPE, transform=axC.transAxes, ha="left", va="bottom", color="0.3", style="italic")
axC.axhline(0, color="0.85", lw=0.5, zorder=0); axC.axvline(0, color="0.85", lw=0.5, zorder=0)
axC.set_xlabel("PC1 (%.0f%%)" % (100 * ve[0]), labelpad=2); axC.set_ylabel("PC2 (%.0f%%)" % (100 * ve[1]), labelpad=1)
C_BOTTOM = yc_top - wc - 0.42

# ---- keys under C: point shapes and recipient colours; B's colour scale
yk = C_BOTTOM - 0.05
h = [Line2D([], [], lw=0, marker="s", ms=6, color=WT, label="WT recipient"),
     Line2D([], [], lw=0, marker="s", ms=6, color=KO, label="PVR KO recipient"),
     Line2D([], [], lw=0, label=" "),                       # keeps the recipients in one column, the groups in the other
     Line2D([], [], lw=0, marker="*", ms=9, color="0.4", label=BOLDN(1, PREP[1][1])),     #: same name as A
     Line2D([], [], lw=0, marker="s", ms=5.5, color="0.4", label=STOCK),
     Line2D([], [], lw=0, marker="o", ms=5.5, color="0.4", label=SUPE)]
axK = ax_in(0.12, yk - 0.52, 2.85, 0.52); axK.axis("off")
axK.legend(handles=h, loc="upper left", frameon=False, borderaxespad=0, ncol=2, columnspacing=0.8, handletextpad=0.3,
           labelspacing=0.35)
# (committee member via author, 12-04): B's colour bar directly under the heat map, its width, title without "B:"
# (was bottom-left, under the PCA keys)
CB_TOP = B_BOTTOM - 0.22
cax = ax_in(XG, CB_TOP - 0.11, wb, 0.11)
cb = fig.colorbar(im, cax=cax, orientation="horizontal", ticks=[-3, -2, -1, 0, 1, 2, 3])
cb.outline.set_linewidth(0.5); cb.ax.tick_params(labelsize=8, length=2, pad=1)
ttl = cax.set_title("log2 response at 90 min, vs untreated same cells", fontsize=8, pad=3)
_bb = ttl.get_window_extent(_rr); _tk = [t.get_window_extent(_rr) for t in cax.get_xticklabels()]
print("B bottom %.2f in; colour bar %.2f-%.2f, title %.2f-%.2f, tick labels down to %.2f; keys %.2f-%.2f"
      % (B_BOTTOM, CB_TOP - 0.11, CB_TOP, _bb.y0 / fig.dpi, _bb.y1 / fig.dpi, min(b.y0 for b in _tk) / fig.dpi, yk - 0.52, yk))
assert _bb.y1 / fig.dpi < B_BOTTOM - 0.05, "colour bar title touches the heat map"
assert min(b.y0 for b in _tk) / fig.dpi > 0.08, "colour bar tick labels too near the page bottom"

STEM = os.path.join(HERE, "Figure 11 rebuild" + (" - ellipse option" if ELL else ""))
for ext in ("pdf", "svg"):
    fig.savefig(STEM + "." + ext, transparent=True, dpi=600)    # 600: the colour bar's gradient (was the 100-dpi default)
fig.savefig(STEM + ".png", dpi=300, facecolor="white")
out = R.loc[ro, co].copy(); out.columns = ["%s to %s" % (LAB[l], REC[l]) for l in co]
pcs = pd.DataFrame({"PC1": scores[:, 0], "PC2": scores[:, 1]}, index=["%s to %s" % (LAB[l], REC[l]) for l in R.columns]).T
with open(STEM + " - values.csv", "w") as fh:
    fh.write("# B: response at 90 min, rows and columns in drawn (clustered) order\n"); out.to_csv(fh)
    fh.write("# C: PCA scores (genes centred, not scaled); variance explained PC1 %.4f PC2 %.4f\n" % (ve[0], ve[1])); pcs.to_csv(fh)
    fh.write("# C: loadings\n"); load.to_csv(fh)
# gates
svg = open(STEM + ".svg", encoding="utf-8").read()
sizes = [float(s) for s in re.findall(r"font-size[:=]\s*\"?([0-9.]+)px", svg)]
sizes += [float(s) for s in re.findall(r"font:\s*(?:italic |bold |normal )*([0-9.]+)px", svg)]
assert sizes and min(sizes) >= 8 - 1e-6, ("RG54: font below 8 pt", sorted(set(sizes))[:5])
bad = [w for w in ("BiCis", "RLuc", "pMO", "Bicis") if w in svg]
assert not bad, ("internal construct name in the figure", bad)
from PIL import Image
a = np.asarray(Image.open(STEM + ".png").convert("L")); e = 9
assert (a[:, -e:] < 200).sum() == 0 and (a[:, :e] < 200).sum() == 0 and (a[-e:, :] < 200).sum() == 0, "ink at the page edge"
print("gates: %d text runs at %s pt; no internal construct names; nothing at the page edge"
      % (len(sizes), sorted(set(round(s, 2) for s in sizes))))
print("wrote %s.{pdf,svg,png} and - values.csv (%.2f x %.2f in)" % (os.path.basename(STEM), W, H))
