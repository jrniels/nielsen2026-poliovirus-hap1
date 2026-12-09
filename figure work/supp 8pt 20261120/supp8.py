"""Shared style and gates for the supplements rebuilt at 8 pt.
 2026-11-20. Same type scale as Figs 9, 10 and S4: ticks and notes 8, axis labels 8.5, panel titles 9,
banner 10 bold, panel letters 12 bold. Pages are 7.0 in wide (print size).
Paths: MS is `manuscript/manuscript 2026`, found from this file; DISS is the `dissertation` folder beside `cameron lab`.
Set SUPP8_MS / SUPP8_DISS to read the same relative paths from another root (used for builds off the device)."""
import os, re, subprocess
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
MS = os.environ.get("SUPP8_MS") or os.path.dirname(os.path.dirname(HERE))
DISS = os.environ.get("SUPP8_DISS") or os.path.join(os.path.dirname(os.path.dirname(MS)), "dissertation")
def ms(*p):
    q = os.path.join(MS, *p); assert os.path.exists(q), q; return q
def ms_either(*p, names):
    """A curated workbook under its renumbered name or its old one: whichever
    exists. Neither or both stops the build."""
    hits = [os.path.join(MS, *p, n) for n in names if os.path.exists(os.path.join(MS, *p, n))]
    assert len(hits) == 1, ("expected exactly one of", p, names, hits); return hits[0]
def diss(*p):
    q = os.path.join(DISS, *p); assert os.path.exists(q), q; return q

W = 7.0
HMAX = 9.0                      # ASM full-page box 7 x 9 in; author 11-20: every page <= 9 in
FS_TICK, FS_LAB, FS_TITLE, FS_BANNER, FS_LET = 8, 8.5, 9, 10, 12
plt.rcParams.update({
    "font.family": "Arial", "font.size": 8, "axes.labelsize": FS_LAB, "axes.titlesize": FS_TITLE,
    "xtick.labelsize": FS_TICK, "ytick.labelsize": FS_TICK, "legend.fontsize": 8, "axes.linewidth": 0.7,
    "xtick.major.width": 0.7, "ytick.major.width": 0.7, "xtick.minor.width": 0.5, "ytick.minor.width": 0.5,
    "xtick.major.size": 3, "ytick.major.size": 3, "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42, "svg.fonttype": "none", "mathtext.fontset": "custom", "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold", "mathtext.sf": "Arial:italic", "mathtext.cal": "Arial",
    "mathtext.default": "regular"})

def it(g):
    """Italic gene symbol; digits stay upright-free of subscripts (6 pt) by using sf = Arial italic."""
    return "$" + re.sub(r"([0-9]+)", r"}\\mathsf{\1}\\it{", r"\it{%s}" % g).replace(r"\it{}", "") + "$"

def page(H):
    fig = plt.figure(figsize=(W, H))
    def ax_in(x, y, w, h, **kw):          # inches from the bottom-left corner
        return fig.add_axes([x / W, y / H, w / W, h / H], **kw)
    return fig, ax_in

def banner(fig, H, text):
    fig.text(0.1 / W, (H - 0.1) / H, text, fontsize=FS_BANNER, fontweight="bold", va="top")

def letter(fig, H, s, x, y):
    """Panel letter with its top-left at (x, y) inches."""
    fig.text(x / W, y / H, s, fontsize=FS_LET, fontweight="bold", va="top", ha="left")

# US spelling. British forms that have reached or could reach a figure; whole words, any case.
UK = ("colour colours coloured grey greys labelled labelling modelled modelling analyse analysed analysing centre centres centred "
      "fibre fibres litre litres metre behaviour favour tumour tumours haem haematopoietic oestrogen foetal anaemia leukaemia "
      "paediatric oedema faeces ageing artefact artefacts catalogue analogue analogues programme signalling travelled cancelled "
      "normalise normalised normalising normalisation optimise optimised characterise characterised organise organised recognise "
      "recognised summarise summarised visualise visualised randomise randomised standardise standardised minimise minimised "
      "maximise maximised localise localised localisation stabilise stabilised utilise utilised synthesise synthesised hybridise "
      "hybridised polarise polarised sensitise sensitised mobilise mobilised immunise immunised neutralise neutralised "
      "catalyse catalysed hydrolyse hydrolysed sulphur aluminium defence licence whilst amongst judgement").split()
def us_spelling(text, where):
    bad = sorted({w for w in re.findall(r"[A-Za-z]+", text) if w.lower() in UK})
    assert not bad, ("British spelling in %s" % where, bad)

def save(fig, stem):
    """Write pdf/svg (transparent, no background rectangle) and png (300 dpi, white); run the gates."""
    w_in, h_in = fig.get_size_inches()
    assert abs(w_in - W) < 1e-6 and h_in <= HMAX + 1e-6, ("page must be %.1f x <= %.1f in (ASM box)" % (W, HMAX), w_in, h_in)
    fig.canvas.draw(); rr = fig.canvas.get_renderer()     # every drawn word inside the page (the edge gate cannot see
    drawn = list(fig.texts)                               # text that lies wholly off the page); draw places axis labels
    for ax in fig.axes:
        if not ax.get_visible(): continue
        drawn += list(ax.texts) + [ax.title, ax._left_title, ax._right_title, ax.xaxis.label, ax.yaxis.label]
        leg = ax.get_legend()
        if leg is not None: drawn += list(leg.get_texts()) + [leg.get_title()]
        for axis, (lo, hi) in ((ax.xaxis, sorted(ax.get_xlim())), (ax.yaxis, sorted(ax.get_ylim()))):
            if not axis.get_visible() or not ax.axison: continue   # axis("off") draws no tick labels (C7 12-02: S5's key axes)
            for tk in axis.get_major_ticks():                 # only ticks inside the view are drawn
                if lo - 1e-9 <= tk.get_loc() <= hi + 1e-9: drawn += [tk.label1, tk.label2]
    for lg in fig.legends: drawn += list(lg.get_texts())
    flat = []                                             # unrotated (0/90 deg) words, for the overlap gate below
    for t in drawn:
        if not t.get_visible() or not t.get_text().strip(): continue
        bb = t.get_window_extent(rr)
        assert bb.x0 >= -0.5 and bb.y0 >= -0.5 and bb.x1 <= fig.bbox.x1 + 0.5 and bb.y1 <= fig.bbox.y1 + 0.5, \
            ("text outside the page", t.get_text()[:40], [round(v / fig.dpi, 2) for v in bb.extents])
        if round(t.get_rotation()) % 90 == 0: flat.append((t.get_text()[:30], bb))
    # no two texts may overlap (C7, 11-20: Fig 8 shipped with two titles drawn over each other, Fig 7 with two [6]
    # labels; neither gate above can see that). Rotated texts are skipped: their boxes overlap without the ink touching.
    sh = 1.0                                              # px shrink per side, so touching boxes pass
    hits = [(p[0], q[0], round(p[1].x0 / fig.dpi, 2), round((fig.bbox.y1 - p[1].y1) / fig.dpi, 2))
            for i, p in enumerate(flat) for q in flat[i + 1:]
            if min(p[1].x1, q[1].x1) - sh > max(p[1].x0, q[1].x0) + sh and min(p[1].y1, q[1].y1) - sh > max(p[1].y0, q[1].y0) + sh]
    assert not hits, ("texts overlap (text, text, x in, y in from top)", hits[:6])
    for ext in ("pdf", "svg"):
        fig.savefig(stem + "." + ext, transparent=True, dpi=600)
    fig.savefig(stem + ".png", dpi=300, facecolor="white")
    svg = open(stem + ".svg", encoding="utf-8").read()
    sizes = [float(s) for s in re.findall(r"font-size[:=]\s*\"?([0-9.]+)px", svg)]
    sizes += [float(s) for s in re.findall(r"font:\s*(?:italic |bold |normal )*([0-9.]+)px", svg)]
    assert sizes and min(sizes) >= 8 - 1e-6, ("RG54: font below 8 pt", sorted(set(sizes))[:5])
    txt = re.sub(r'data:image/[^"]+', "", svg)              # rasterized scatters are base64: not text
    bad = [w for w in ("BiCis", "Bicis", "RLuc", "pRLuc", "pMO", "Expt ", "expt ", "catalog") if w in txt]
    assert not bad, ("internal names on the page", bad)
    us_spelling(" ".join(re.findall(r">([^<>]+)<", txt)), os.path.basename(stem) + " (drawn text)")
    from PIL import Image
    a = np.asarray(Image.open(stem + ".png").convert("L")); e = 9
    assert (a[:, -e:] < 200).sum() == 0 and (a[:, :e] < 200).sum() == 0 and (a[-e:, :] < 200).sum() == 0 and \
        (a[:e, :] < 200).sum() == 0, "ink at the page edge"
    try:
        f = subprocess.run(["pdffonts", stem + ".pdf"], capture_output=True, text=True).stdout.splitlines()[2:]
        fams = sorted({l.split()[0].split("+")[-1] for l in f if l.strip()})
        assert all(x.startswith("Arial") for x in fams), fams
    except FileNotFoundError:
        fams = ["(pdffonts not installed)"]
    print("gates: %d text runs, sizes %s pt; no internal names; nothing at the edge; fonts %s"
          % (len(sizes), sorted(set(round(s, 2) for s in sizes)), ", ".join(fams)))

def pow10_yaxis(fig, ax, exps, pad_pt=3.5):
    """Log y axis labelled 10^e with the exponent set at 8 pt, raised (mathtext superscripts render at ~5.6 pt).
    Draws the labels as text; the axis keeps its ticks."""
    from matplotlib.transforms import offset_copy
    ax.set_yticks([10.0 ** e for e in exps]); ax.set_yticklabels([""] * len(exps))
    ax.yaxis.set_minor_locator(plt.LogLocator(subs=np.arange(2, 10))) if False else None
    fig.canvas.draw(); r = fig.canvas.get_renderer()
    tr = ax.get_yaxis_transform()
    for e in exps:
        s = str(e).replace("-", "−")
        t = ax.text(0, 10.0 ** e, s, fontsize=8, ha="right", va="bottom",
                    transform=offset_copy(tr, fig=fig, x=-pad_pt, y=-0.5, units="points"))
        w = t.get_window_extent(renderer=r).width * 72.0 / fig.dpi
        ax.text(0, 10.0 ** e, "10", fontsize=8, ha="right", va="center",
                transform=offset_copy(tr, fig=fig, x=-pad_pt - w - 0.3, y=0, units="points"))

def insert_panel(stem, src_pdf, clip_in, at_in, H, src_page_w=None):
    """Place a vector panel cut from another PDF (clip, inches) at 100% scale with its top-left at at_in (inches), into
    stem.pdf; then re-render stem.png from the result (300 dpi) and re-check the page edge. Used for artwork we cannot
    redraw (BioRender, a collaborator's figure). Its text is not ours, so the vector gate above does not cover it."""
    import pymupdf as fz
    from PIL import Image
    I = 72.0
    out = fz.open(stem + ".pdf"); src = fz.open(src_pdf)
    x0, y0, x1, y1 = clip_in
    clip = fz.Rect(x0 * I, y0 * I, x1 * I, y1 * I)
    # strip the source page's text outside the clip: show_pdf_page embeds the whole page, so clipped-away text
    # (an old figure's labels, off-page words, other fonts) would otherwise ride along invisibly in the PDF text layer
    sp, B, m = src[0], 1e4, 4.0   # m: margin (pt) so a glyph whose font box only grazes the clip edge is kept
    for r in (fz.Rect(-B, -B, B, clip.y0 - m), fz.Rect(-B, clip.y1 + m, B, B), fz.Rect(-B, -B, clip.x0 - m, B), fz.Rect(clip.x1 + m, -B, B, B)):
        sp.add_redact_annot(r)
    sp.apply_redactions(images=fz.PDF_REDACT_IMAGE_NONE, graphics=fz.PDF_REDACT_LINE_ART_NONE)
    rect = fz.Rect(at_in[0] * I, at_in[1] * I, (at_in[0] + x1 - x0) * I, (at_in[1] + y1 - y0) * I)
    out[0].show_pdf_page(rect, src, 0, clip=clip)
    tmp = stem + ".tmp.pdf"; out.save(tmp, garbage=3, deflate=True); out.close(); os.replace(tmp, stem + ".pdf")
    pg = fz.open(stem + ".pdf")[0]
    pg.get_pixmap(dpi=300, alpha=False).save(stem + ".png")
    a = np.asarray(Image.open(stem + ".png").convert("L")); e = 9
    assert (a[:, -e:] < 200).sum() == 0 and (a[:, :e] < 200).sum() == 0 and (a[-e:, :] < 200).sum() == 0, "ink at the page edge"
    us_spelling(pg.get_text("text"), os.path.basename(stem) + " (page after insertion)")
    print("inserted %s %s at %s (100%%)" % (os.path.basename(src_pdf), clip_in, at_in))
