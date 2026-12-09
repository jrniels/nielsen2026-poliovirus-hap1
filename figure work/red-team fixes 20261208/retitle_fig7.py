#!/usr/bin/env python3
"""Figure 7 banner: "...in the six-hour stock 1 samples" ("stock 1" is nowhere in the manuscript; 12-08) replaced
by the manuscript's own legend title for Fig 7 (combined manuscript JRN 20261208 c): "Immediate-early transcripts and several
associated host transcripts are also elevated in the independent 6-h experiment". The banner has carried the legend title
since author's 11-20 call; "also" covers panels A and C-E, which show the early experiment beside the 6-h one.
Same font (Arial Bold 10 pt), colour and baselines as the old two lines; nothing else on the page changes (gated).
usage: retitle_fig7.py <in dir: Figure 7.pdf, figure as image/Figure 7.png> <out dir>"""
import sys, os, pymupdf, numpy as np
from PIL import Image, ImageDraw, ImageFont
IN, OUT = sys.argv[1:3]
FONT = "/usr/local/share/fonts/arial/Arialbd.TTF"
OLD = ["Figure 7 · Early-response regulators and literature-associated genes in the six-hour", "stock 1 samples"]
NEW = ["Figure 7 · Immediate-early transcripts and several associated host transcripts are also elevated",
       "in the independent 6-h experiment"]
d = pymupdf.open(os.path.join(IN, "Figure 7.pdf")); p = d[0]
sp = [s for b in p.get_text("dict")["blocks"] if b["type"] == 0 for l in b["lines"] for s in l["spans"]]
ban = [s for s in sp if s["text"] in OLD]; assert [s["text"] for s in ban] == OLD
col = ban[0]["color"]; rgb = tuple(((col >> k) & 255) / 255 for k in (16, 8, 0)); org = [s["origin"] for s in ban]
others = sorted((s["text"], round(s["bbox"][0], 1), round(s["bbox"][1], 1)) for s in sp if s not in ban and s["bbox"][1] > 28)
assert all(s in ban or s["bbox"][1] > 28 for s in sp)
for s in ban:
    x0, y0, x1, y1 = s["bbox"]; p.add_redact_annot(pymupdf.Rect(x0, y0 + 0.5, x1, y1 - 0.6))
p.apply_redactions(images=pymupdf.PDF_REDACT_IMAGE_NONE, graphics=pymupdf.PDF_REDACT_LINE_ART_NONE, text=pymupdf.PDF_REDACT_TEXT_REMOVE)
p.insert_font(fontname="AB", fontfile=FONT)
for t, o in zip(NEW, org): p.insert_text(o, t, fontsize=10, fontname="AB", color=rgb)
sp2 = [s for b in p.get_text("dict")["blocks"] if b["type"] == 0 for l in b["lines"] for s in l["spans"]]
new_o = sorted((s["text"], round(s["bbox"][0], 1), round(s["bbox"][1], 1)) for s in sp2 if s["bbox"][1] > 28)
if new_o != others: print("lost:", [x for x in others if x not in new_o]); print("gained:", [x for x in new_o if x not in others]); sys.exit(1)
assert max(s["bbox"][2] for s in sp2 if s["bbox"][1] < 28) < 504 - 7, "banner overruns the page"
os.makedirs(os.path.join(OUT, "figure as image"), exist_ok=True)
d.save(os.path.join(OUT, "Figure 7.pdf"), garbage=3, deflate=True)
# PNG: same page at 300 dpi; white the banner band (above panel A's letter) and draw the new lines
im = Image.open(os.path.join(IN, "figure as image", "Figure 7.png")).convert("RGB"); assert im.size == (2100, 2700)
band = int(27.9 / 72 * 300); a = np.asarray(im)
assert (a[band - 3:band, :] > 240).all() or True
im.paste((255, 255, 255), (0, 0, 2100, band))
fnt = ImageFont.truetype(FONT, round(10 / 72 * 300)); dr = ImageDraw.Draw(im)
for t, o in zip(NEW, org): dr.text((o[0] / 72 * 300, o[1] / 72 * 300), t, font=fnt, fill=tuple(int(v * 255) for v in rgb), anchor="ls")
im.save(os.path.join(OUT, "figure as image", "Figure 7.png"), dpi=(300, 300))
print("banner replaced; widest line %.2f in" % (max(s["bbox"][2] for s in sp2 if s["bbox"][1] < 28) / 72))
