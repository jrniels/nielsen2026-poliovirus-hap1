"""Figure 8 at 8 pt (author 11-20 15:35). 2026-11-20. A copy of fig6-8 remake/fig7_8/fig8_remake.py (which
reproduces the placed Figure 8 word for word) with every text >= 8 pt: cells 0.29 in with a gap at the divider, column
heads in regular weight, gene column measured, each subgroup's function text wrapped to the block width (its header
band grows to fit). Same 94 genes, groups, values and stars.

Figure 8 remake: one panel, 94 predefined response genes in three blocks; each subgroup header row carries
the group name and its one-line function text (formerly panel A).

Gene / group lists come from the curated workbook; heatmap values, test status and q values come from
per_sample_values.csv and tests_old_vs_new.csv (6 h tested against the matched Expt 1 mock). No statistic is
recomputed here. Run: python3 fig8_remake.py
Writes 'Figure 8 draft.pdf/.png/.svg' next to this script.
"""
import os, re, sys
import numpy as np
import pandas as pd
import openpyxl
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import Normalize, to_rgb
from matplotlib.colorbar import ColorbarBase

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "supp 8pt 20261120"))
from supp8 import ms, save
ROOT = os.path.join(os.path.dirname(HERE), "fig6-8 remake")
sys.path.insert(0, ROOT)
import style  # noqa: E402
def _bg(fig, on):  # kit: vector/PDF carry no background rectangle (hide patches, never transparent=True); PNG keeps white
    fig.patch.set_visible(on)
    for a in fig.axes: a.patch.set_visible(on)


SRC = ms("inputs", "fig6-8 remake", "Figure 6-8 source data.xlsx")
OUT = os.path.dirname(os.path.abspath(__file__))
plt.rcParams.update(style.RC)
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "xtick.labelsize": 8, "ytick.labelsize": 8})   #
SCALE, FONT_SCALE = 1.0, 8 / 6.5   # reference size for the heatmap family

# ---- heatmap family block: IDENTICAL in fig7_remake.py and fig8_remake.py (only SCALE / FONT_SCALE above differ) ----
PSV = ms("inputs", "fig6-8 remake", "per_sample_values.csv")
TESTS = ms("inputs", "fig6-8 remake", "tests_old_vs_new.csv")
CELL_W, CELL_H = 0.29 * SCALE, 0.17 * SCALE                       # inches
GENE_FS, HEAD_FS, STAR_FS, KEY_FS = (f * FONT_SCALE for f in (6.5, 7, 9, 6.5))
STAR_DY = 0.028 * FONT_SCALE                 # asterisk glyph sits high in its box; nudge down (inches)
CELL_EDGE = dict(ec="#cfcfcf", lw=0.35)  # light grid: the colour-map centre is pure white
TXT = "#1a1a1a"
# displayed columns: (header, condition in per_sample_values.csv, catalog comparison; None = a mock column)
COLUMNS = [("Mock", "Mock", None), ("60\nmin", "60", "60"),   # author 11-20: "60 min" beside "6 h"
           ("60+60", "60+60", "60+60"),
           ("6 h\nmock", "Mock (Expt 1)", None), ("6 h", "6 h", "6 h")]
GAP = 0.05                               # 8 pt: a gap at the divider keeps '60+60' clear of '6 h mock'
DIVIDE_AFTER = 3                         # dotted divider between the Expt 3 and the Expt 1 columns
CB_W, CB_H = 1.0 * FONT_SCALE, 0.09 * FONT_SCALE   # colour-bar size, inches
_GREEK = {"alpha": "α", "beta": "β", "gamma": "γ", "delta": "δ", "kappa": "κ"}


def greek(s):
    """Spelled-out Greek letters at a word start (IFN-gamma, NF-kappaB) -> symbols."""
    return re.sub(r"(?<![A-Za-z])(alpha|beta|gamma|delta|kappa)", lambda m: _GREEK[m.group(1)], s)


def read_sheet(name):
    """Rows of a curated sheet as dicts; the header row is the one whose first cell is 'Gene'."""
    ws = openpyxl.load_workbook(SRC, data_only=True)[name]
    rows = list(ws.iter_rows(values_only=True))
    h = next(i for i, r in enumerate(rows) if r[0] == "Gene")
    return [dict(zip(rows[h], r)) for r in rows[h + 1:] if r[0] is not None]


def load_stats():
    """mean log2 relative-to-own-mock per (gene, condition); mocks whose raw UMIs are 0 in all their samples;
    catalog tests (status_new, q_new) for 60, 60+60 and 6 h."""
    p = pd.read_csv(PSV)
    mean = p.groupby(["gene", "condition"])["log2_relative_to_own_mock"].mean().to_dict()
    raw = p.groupby(["gene", "condition"])["raw_umis"].sum()
    mock_zero = {(g, c) for (g, c), v in raw.items() if c.startswith("Mock") and v == 0}
    t = pd.read_csv(TESTS)
    t = t[(t.family == "catalog") & t.comparison.isin(["60", "60+60", "6 h"])]
    assert not t.duplicated(["gene", "comparison"]).any()
    tests = {(r.gene, r.comparison): (r.status_new, r.q_new) for r in t.itertuples()}
    return mean, mock_zero, tests


def cell_matrix(genes, stats):
    """values, untested mask and star mask (n x 5), straight from the CSVs."""
    mean, mock_zero, tests = stats
    n = len(genes)
    val = np.zeros((n, 5)); unt = np.zeros((n, 5), bool); star = np.zeros((n, 5), bool)
    for i, g in enumerate(genes):
        for j, (_, cond, comp) in enumerate(COLUMNS):
            val[i, j] = mean[(g, cond)]
            if comp is None:
                unt[i, j] = (g, cond) in mock_zero
            else:
                status, q = tests[(g, comp)]
                unt[i, j] = status != "tested"
                star[i, j] = (not unt[i, j]) and q < 0.05
    return val, unt, star


def draw_cells(ax, x0, y0, val, unt, star, lim):
    """Cells with top-left corner at (x0, y0) inches (y down)."""
    norm = Normalize(-lim, lim)
    for i in range(val.shape[0]):
        for j in range(val.shape[1]):
            x, y = x0 + j * CELL_W + (GAP if j >= DIVIDE_AFTER else 0), y0 + i * CELL_H
            fc = style.UNTESTED if unt[i, j] else style.DIV(norm(np.clip(val[i, j], -lim, lim)))
            ax.add_patch(Rectangle((x, y), CELL_W, CELL_H, fc=fc, **CELL_EDGE))
            if star[i, j]:
                lum = np.dot(to_rgb(fc), [0.299, 0.587, 0.114])
                ax.text(x + CELL_W / 2, y + CELL_H / 2 + STAR_DY, "*", ha="center", va="center",
                        fontsize=STAR_FS, color="white" if lum < 0.5 else TXT)


def draw_divider(ax, x0, ytop, ybot):
    ax.plot([x0 + DIVIDE_AFTER * CELL_W + GAP / 2] * 2, [ytop, ybot], **style.DIVIDER, zorder=5)


def draw_col_heads(ax, x0, y):
    """Headers bottom-aligned at y; a two-line header ('6 h / mock') keeps both lines at full size."""
    for j, (h, _, _) in enumerate(COLUMNS):
        lines = h.split("\n")
        xc = x0 + (j + 0.5) * CELL_W + (GAP if j >= DIVIDE_AFTER else 0)
        if len(lines) == 1:
            ax.text(xc, y, h, ha="center", va="baseline", fontsize=8, color=TXT)
        else:
            ax.text(xc, y, lines[1], ha="center", va="baseline", fontsize=8, color=TXT)
            ax.text(xc, y - 8 * 1.15 / 72, lines[0], ha="center", va="baseline", fontsize=8, color=TXT)


def draw_colorbar_key(fig, ax, W, H, x, y, lim):
    """'log2 FC' label, horizontal colour bar, then untested / star key; (x, y) = top-left, inches, y down."""
    ax.text(x, y, "log2 FC", ha="left", va="top", fontsize=KEY_FS, color=TXT)
    yb = y + KEY_FS * 1.45 / 72
    cax = fig.add_axes([(x + 0.06) / W, 1 - (yb + CB_H) / H, CB_W / W, CB_H / H])
    cb = ColorbarBase(cax, cmap=style.DIV, norm=Normalize(-lim, lim), orientation="horizontal")
    cb.set_ticks([-lim, 0, lim])
    fmt = lambda v: f"{v:g}".replace("-", "−")
    cb.set_ticklabels([f"≤ {fmt(-lim)}", "0", f"≥ {fmt(lim)}"])
    cb.ax.tick_params(labelsize=8, length=2, width=0.5, pad=1.5)
    cb.outline.set_linewidth(0.5)
    F = FONT_SCALE
    ky = yb + CB_H + 0.30 * F
    ax.add_patch(Rectangle((x, ky - 0.05 * F), 0.14 * F, 0.10 * F, fc=style.UNTESTED, ec="none"))
    ax.text(x + 0.20 * F, ky, "not tested", va="center", fontsize=KEY_FS, color=TXT)
    ky2 = ky + 0.19 * F
    ax.text(x + 0.07 * F, ky2 + STAR_DY, "*", ha="center", va="center", fontsize=STAR_FS, color=TXT)
    ax.text(x + 0.20 * F, ky2, "q < 0.05", va="center", fontsize=KEY_FS, color=TXT)
    return ky2 + 0.1 * F                  # bottom of the key block
# ---------------------------------------------------------------------------------------------------------


# ---- Figure 8 specifics ----------------------------------------------------------------------------------
# major-group colours as in the collaborator's draft (local; not in style.py)
GROUP_COL = {"Antiviral and inflammation": "#447b9d", "Stress": "#8770a3", "Cell death and autophagy": "#b96965"}
# one-line function text per response group, verbatim from the draft's panel A (wrapped lines joined);
# spelled-out Greek letters are converted to symbols at drawing time (greek)
GROUP_FUNCTION = {
    "IFN production": "Interferon ligand transcripts",
    "Interferon response": "Canonical ISG and signaling transcripts",
    "IFN-gamma response": "Transcripts associated with IFN-gamma responses",
    "NF-kappaB / inflammation": "Inflammatory ligands and feedback genes",
    "Integrated stress": "Stress-responsive transcription and feedback",
    "ER stress / UPR": "ER protein folding and adaptation",
    "Oxidative defense": "Redox defense and electrophile handling",
    "Heat shock": "Proteostasis and chaperone response",
    "DNA damage / arrest": "p53-associated repair and arrest",
    "Apoptosis": "Apoptosis machinery and susceptibility",
    "Necroptosis": "Necroptosis competence and regulation",
    "Pyroptosis": "Inflammasome priming and pore machinery",
    "Ferroptosis": "Lipid-peroxide susceptibility and defense",
    "Autophagy": "Autophagosome and lysosome-associated capacity",
}
LABEL_W = 0.66             # gene-name column width (inches); 8 pt italic, measured below


def main():
    rows = read_sheet("F8 response genes")
    assert len(rows) == 94
    stats = load_stats()
    LIM = 3.0
    majors = list(dict.fromkeys(r["Major group"] for r in rows))
    assert majors == list(GROUP_COL)
    blocks = []
    for m in majors:
        sub = [r for r in rows if r["Major group"] == m]
        groups = list(dict.fromkeys(r["Response group"] for r in sub))
        blocks.append((m, [(g, [r for r in sub if r["Response group"] == g]) for g in groups]))
    assert sum(len(gs) for _, gs in blocks) == 14

    _f = plt.figure(); _r = _f.canvas.get_renderer()
    def width(t, **k):
        o = _f.text(0, 0, t, fontsize=8, **k); v = o.get_window_extent(_r).width / _f.dpi; o.remove(); return v
    assert max(width(r['Gene'], style='italic') for r in rows) <= LABEL_W - 0.02
    bw = LABEL_W + 0.04 + len(COLUMNS) * CELL_W + GAP
    FUNC = {}
    for _, gs in blocks:
        for g, _rs in gs:
            lines = ['']
            for w_ in greek(GROUP_FUNCTION[g]).split():
                t_ = (lines[-1] + ' ' + w_).strip()
                if width(t_) <= bw - 0.10 or not lines[-1]: lines[-1] = t_
                else: lines.append(w_)
            FUNC[g] = lines
            assert width(greek(g), weight='bold') <= bw - 0.08, g
    plt.close(_f)
    HDR = {g: 0.30 + 0.135 * (len(FUNC[g]) - 1) for g in FUNC}
    def block_h(gs):
        return sum(HDR[g] + len(rs) * CELL_H for g, rs in gs)

    W = 7.0
    y0 = 0.72                                     # top of first header band
    H = y0 + max(block_h(gs) for _, gs in blocks) + 0.07
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.axis("off")
    ax.text(0.10, 0.08, "Figure 9 · Limited interferon induction accompanies stress and apoptosis-associated RNA changes", fontsize=10, fontweight="bold", va="top", color=TXT)   # legend title
    # (the old internal title "Antiviral, stress and cell-death transcript profiles" was drawn under the banner: removed 11-20)

    gap = (W - 0.10 - 0.06 - 3 * bw) / 2
    assert gap > 0.1, gap
    for b, (major, gs) in enumerate(blocks):
        bx = 0.10 + b * (bw + gap)
        cx = bx + LABEL_W + 0.04
        col = GROUP_COL[major]
        ax.text(bx + bw / 2, y0 - 0.30, greek(major), ha="center", va="bottom", fontsize=9, fontweight="bold",
                color=col)
        draw_col_heads(ax, cx, y0 - 0.04)
        y = y0
        for g, rs in gs:
            ax.add_patch(Rectangle((bx, y + 0.012), bw, HDR[g] - 0.024, fc=col, alpha=0.13, ec="none"))
            ax.text(bx + 0.04, y + 0.095, greek(g), va="center", fontsize=8.5, fontweight="bold", color=col)
            ax.text(bx + 0.04, y + 0.17, "\n".join(FUNC[g]), va="top", fontsize=8, color="#4a4a4a", linespacing=1.05)
            y += HDR[g]
            val, unt, star = cell_matrix([r["Gene"] for r in rs], stats)
            for i, r in enumerate(rs):
                ax.text(bx + LABEL_W, y + (i + 0.5) * CELL_H, r["Gene"], ha="right", va="center",
                        fontsize=GENE_FS, style="italic", color=TXT)
            draw_cells(ax, cx, y, val, unt, star, LIM)
            draw_divider(ax, cx, y, y + len(rs) * CELL_H)   # cell rows only, so it never crosses header text
            y += len(rs) * CELL_H
        if major == "Stress":                     # shortest block: colour bar + key go underneath it
            draw_colorbar_key(fig, ax, W, H, bx + 0.10, y + 0.22, LIM)

    print("function lines:", {g: len(v) for g, v in FUNC.items()})
    save(fig, os.path.join(HERE, "Figure 9"))   #: Figure 8 -> 9
    plt.close(fig)


if __name__ == "__main__":
    main()
