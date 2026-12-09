#!/usr/bin/env python3
"""Figure 1 with B reverted (G-300, 2026-12-08; author: "keep my new 1a and 1c but revert the 1b... to what [it] was").
A and C stay author's BioRender drawings; B goes back to the raster cut from collaborator's page, as it was before 12-05.
A author's BioRender drawing, `ms 1a.svg`, trimmed to its drawing and scaled so it is 2.08 in tall (text ~11 pt).
B PLACEHOLDER cut from collaborator's raster, as A-G were before 12-05, enlarged up to 1.28x.
   Its internal text stays raster and partly below 8 pt, as D-G do.
C author's BioRender drawing, `ms 1c.svg`, at the column width (text ~11 pt).
A-C are vector, inserted into the PDF after the matplotlib page is saved (as in Figs 2, 3); the vector lacks them.
D-G PLACEHOLDERS cut from collaborator's single 1536 x 1024 raster (he describes it as conceptual; no numeric source), unedited,
   enlarged up to 1.18x, y axes aligned (12-04). Letters and panel titles are set in Arial.
SOURCE sources/Figure 1 (placed until 20261120).pdf (D-G); ms 1a.svg, ms 1c.svg, the B PDF (A-C; md5-gated).
NEEDS rsvg-convert (vector -> PDF, text kept as Arial), pymupdf.
OUT Figure 1.{pdf,svg,png}. Text inside D-G stays raster and partly below 8 pt (smallest ~5.8 pt).
"""
import os, sys, io, hashlib, subprocess, tempfile
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "supp 8pt 20261120"))
import numpy as np, fitz
import pymupdf as fz
from PIL import Image
from supp8 import ms, page, letter, save, plt, FS_BANNER
HERE = os.path.dirname(os.path.abspath(__file__))
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()[:12]
SRC = os.path.join(HERE, "sources", "Figure 1 (placed until 20261120).pdf")
blk = [b for b in fitz.open(SRC)[0].get_text("dict")["blocks"] if b["type"] == 1]
assert len(blk) == 1 and (blk[0]["width"], blk[0]["height"]) == (1536, 1024)
IM = np.asarray(Image.open(io.BytesIO(blk[0]["image"])).convert("RGB"))
PPI = 1536 / 7.5                                           # the raster's pixels per inch on the old page
CUT = {"D": (0, 425, 555, 690), "E": (560, 425, 1052, 690), "F": (1058, 425, 1536, 690), "G": (0, 738, 582, 1000)}
TITLE = {"A": "Viral infection of a cell population", "B": "Microfluidic trapping of individual cells",
         "C": "Single-cell infection progression", "D": "Individual single-cell fluorescence trajectories",
         "E": "Population-average fluorescence", "F": "Distribution of infection start times",
         "G": "Correlation of infection start time between reporters"}
# A-C sources, gated on the md5 of the file read (a re-saved drawing stops the build until it is looked at)
ART = {"A": ("ms 1a.svg", "88d62dfd4516"), "C": ("ms 1c.svg", "71e905830ea6")}
# B's raster cut and the fragment of A's caption inside it, from the pre-12-05 build (page pixels)
CUT["B"] = (522, 45, 1010, 378)
WHITE_B = (522, 290, 545, 378)
SMAX_B = 1.28
XL, WL = 0.17, 3.41                                        # left column: x, width (in)
XR, WR, SMAX = 3.75, 3.2, 1.18                             # right column
TB, GAP = 0.24, 0.12                                       # title band, minimum gap between panels (in)
A_H = 2.08                                                 # A's height (in): its text then ~11 pt, as C's
H = 8.15
TMP = tempfile.mkdtemp()
def art_pdf(k):
    rel, want = ART[k]; p = ms(rel); assert md5(p) == want, (k, rel, md5(p), want)
    if p.endswith(".svg"):
        q = os.path.join(TMP, k + ".pdf"); subprocess.run(["rsvg-convert", "-f", "pdf", p, "-o", q], check=True); return q
    return p
def ink_clip(pdf, pad=1.5):                                # the drawing's extent (pt), from a 150-dpi raster
    pg = fz.open(pdf)[0]; pix = pg.get_pixmap(dpi=150, alpha=False)
    a = np.frombuffer(pix.samples, np.uint8).reshape(pix.h, pix.w, pix.n)[..., :3]; ys, xs = np.where(a.min(axis=2) < 240)
    k = 72 / 150; r = pg.rect
    return fz.Rect(max(r.x0, xs.min() * k - pad), max(r.y0, ys.min() * k - pad), min(r.x1, (xs.max() + 1) * k + pad), min(r.y1, (ys.max() + 1) * k + pad))
def min_text_pt(pdf, clip, s):
    sz = [sp["size"] for b in fz.open(pdf)[0].get_text("dict", clip=clip)["blocks"] if b["type"] == 0 for l in b["lines"] for sp in l["spans"] if sp["text"].strip()]
    return min(sz) * s if sz else None
PDF = {k: art_pdf(k) for k in "AC"}; CLIP = {k: ink_clip(PDF[k]) for k in "AC"}
SC = {"A": A_H * 72 / CLIP["A"].height, "C": WL * 72 / CLIP["C"].width}
for k in "AC":
    assert CLIP[k].width * SC[k] / 72 <= WL + 1e-6, (k, "wider than the column")
    t = min_text_pt(PDF[k], CLIP[k], SC[k]); print("panel %s: scale %.3f, %.2f x %.2f in, smallest text %.2f pt" % (k, SC[k], CLIP[k].width * SC[k] / 72, CLIP[k].height * SC[k] / 72, t))
    assert t is None or t >= 7.95, (k, "text below 8 pt", t)
fig, ax_in = page(H)
fig.text(0.1 / 7.0, (H - 0.1) / H, "Figure 1 · Single-cell analysis of viral infection dynamics reveals host-dependent\n"
         "heterogeneity in infection", fontsize=FS_BANNER, fontweight="bold", va="top", linespacing=1.15)
def yaxis_px(px):                                          # column of the y-axis line: longest dark vertical run, left half
    dark = px.mean(axis=2) < 110; best = []
    for c in range(int(px.shape[1] * 0.45)):
        run = m = 0
        for v in dark[:, c]:
            run = run + 1 if v else 0; m = max(m, run)
        best.append(m)
    top = max(best); cols = [c for c, m in enumerate(best) if m >= 0.9 * top]
    assert top > 0.6 * px.shape[0] and max(cols) - min(cols) <= 3, ("no single y-axis line", top, cols)
    return float(np.mean(cols))
def scale_of(k):
    x1, y1, x2, y2 = CUT[k]; return min(WR / ((x2 - x1) / PPI), SMAX)
AX = {k: yaxis_px(IM[CUT[k][1]:CUT[k][3], CUT[k][0]:CUT[k][2]]) for k in "DEFG"}
YAX = max(XR + AX[k] / PPI * scale_of(k) for k in "DEFG")    # common page x of D-G's y axes
print("y-axis line in each piece (px):", AX, "-> page x %.3f in" % YAX)
TOP = H - 0.62
y = TOP                                                    # right column: D-G as before
for k in "DEFG":
    x1, y1, x2, y2 = CUT[k]; px = IM[y1:y2, x1:x2].copy(); s = scale_of(k)
    wi, hi = px.shape[1] / PPI * s, px.shape[0] / PPI * s
    letter(fig, H, k, XR - 0.13, y + 0.02)
    fig.text((XR + 0.08) / 7.0, (y - 0.03) / H, TITLE[k], fontsize=9, va="top")
    xi = YAX - AX[k] / PPI * s
    ink = np.where((px.mean(axis=2) < 200).any(axis=0))[0]
    assert xi >= XR - 1e-9 and xi + (ink.max() + 1) / PPI * s <= 6.95, (k, xi)
    ax = ax_in(xi, y - TB - hi, wi, hi); ax.imshow(px, interpolation="none", aspect="auto"); ax.axis("off")
    y -= TB + hi + GAP
BOTTOM = y + GAP
print("column DEFG bottom at %.2f in" % BOTTOM)
# left column: A-C, the spare height shared between the two gaps so the column ends level with D-G
BX1, BY1, BX2, BY2 = CUT["B"]
BPX = IM[BY1:BY2, BX1:BX2].copy()
a, b, c, d = WHITE_B; BPX[b - BY1:d - BY1, a - BX1:c - BX1] = 255
HT = {k: CLIP[k].height * SC[k] / 72 for k in "AC"}
# B is the one panel whose size is free, so it takes the height left over once A, C, the three
# title bands and two GAP-wide gaps are placed. C (the BioRender drawing) is 0.16 in taller than
# the raster C it replaced, so B cannot keep the full 1.28x of the pre-12-05 page.
B_AVAIL = TOP - BOTTOM - 3 * TB - 2 * GAP - HT["A"] - HT["C"]
SC_B = min(WL / ((BX2 - BX1) / PPI), SMAX_B, B_AVAIL / ((BY2 - BY1) / PPI))
B_W, B_H = (BX2 - BX1) / PPI * SC_B, (BY2 - BY1) / PPI * SC_B
print("panel B: raster cut, scale %.3f (cap %.2f), %.2f x %.2f in" % (SC_B, SMAX_B, B_W, B_H))
HT["B"] = B_H
g = (TOP - BOTTOM - 3 * TB - sum(HT.values())) / 2; assert g >= GAP, ("left column too tall", g)
AT = {}
y = TOP
for k in "ABC":
    letter(fig, H, k, XL - 0.13, y + 0.02)
    fig.text((XL + 0.08) / 7.0, (y - 0.03) / H, TITLE[k], fontsize=9, va="top")
    if k == "B":
        ax = ax_in(XL, y - TB - B_H, B_W, B_H); ax.imshow(BPX, interpolation="none", aspect="auto"); ax.axis("off")
    else:
        AT[k] = (XL, H - (y - TB))                         # top-left, inches from the page top
    y -= TB + HT[k] + g
print("column ABC gaps %.2f in; bottom at %.2f in" % (g, y + g))
stem = os.path.join(HERE, "Figure 1 bB")
save(fig, stem)
out = fz.open(stem + ".pdf")
for k in "AC":                                             # vector insertion, scaled, clipped to the drawing
    src = fz.open(PDF[k]); c = CLIP[k]; x, yt = AT[k]
    rect = fz.Rect(x * 72, yt * 72, x * 72 + c.width * SC[k], yt * 72 + c.height * SC[k])
    out[0].show_pdf_page(rect, src, 0, clip=c)
tmp = stem + ".tmp.pdf"; out.save(tmp, garbage=3, deflate=True); out.close(); os.replace(tmp, stem + ".pdf")
pg = fz.open(stem + ".pdf")[0]
pg.get_pixmap(dpi=300, alpha=False).save(stem + ".png")
a = np.asarray(Image.open(stem + ".png").convert("L")); e = 9
assert (a[:, -e:] < 200).sum() == 0 and (a[:, :e] < 200).sum() == 0 and (a[-e:, :] < 200).sum() == 0, "ink at the page edge"
print("wrote Figure 1 bB.{pdf,svg,png}; A and C inserted into the pdf and png")
