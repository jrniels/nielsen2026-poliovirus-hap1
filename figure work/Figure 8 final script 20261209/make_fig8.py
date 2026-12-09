#!/usr/bin/env python3
"""Figure 8 as placed (figures/Figure 08, 12-08).

Base: base/Figure 8 (build_fig7 output, 12-03).pdf. That build's own script (main 8pt 20261120/build_fig7.py) no longer
reproduces it on this Mac (function column 1 pt off, one label wraps differently), so the base is kept as a file.
Edit: the heading span "immediate early" -> "immediate-early", set in Arial Bold 9 pt at the old span's left edge
(same method as fixes/replace_span_text.py; font paths point at the system Arial).
Gate: every other text span must be unchanged.
Run: python3 make_fig8.py Writes: Figure 8.pdf beside this script.
"""
import os, pymupdf
HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join((os.environ.get("NIELSEN_DATA") or os.path.join(os.path.dirname(os.path.dirname(HERE)), "data")), "sources", "Figure 8 (build_fig7 output, 12-03).pdf")
OUT = os.path.join(HERE, "Figure 8.pdf")
FONTS = {"Arial-BoldMT": os.environ.get("NIELSEN_FONT_BOLD", "/System/Library/Fonts/Supplemental/Arial Bold.ttf")}
OLD = "Routes from immediate early proteins to lipid metabolism"
NEW = "Routes from immediate-early proteins to lipid metabolism"

d = pymupdf.open(SRC); p = d[0]
def spans(): return [s for b in p.get_text("dict")["blocks"] if b["type"] == 0 for l in b["lines"] for s in l["spans"]]
before = spans()
hit = [s for s in before if s["text"] == OLD]; assert len(hit) == 1, len(hit)
s = hit[0]; assert s["font"] in FONTS, s["font"]
x0, y0, x1, y1 = s["bbox"]
p.add_redact_annot(pymupdf.Rect(x0 + 0.2, y0 + 1, x1 - 0.2, y1 - 1))
p.apply_redactions(images=pymupdf.PDF_REDACT_IMAGE_NONE, graphics=pymupdf.PDF_REDACT_LINE_ART_NONE, text=pymupdf.PDF_REDACT_TEXT_REMOVE)
p.insert_font(fontname=s["font"], fontfile=FONTS[s["font"]])
c = s["color"]
p.insert_text(s["origin"], NEW, fontsize=s["size"], fontname=s["font"], color=tuple(((c >> k) & 255) / 255 for k in (16, 8, 0)))
norm = lambda x: x.replace("\xa0", " ").replace("\xad", "-")
key = lambda t: (norm(t["text"]), round(t["bbox"][0], 1), round(t["bbox"][1], 1))
a = sorted(key(t) for t in before if norm(t["text"]) != norm(OLD))
b = sorted(key(t) for t in spans() if norm(t["text"]) != norm(NEW))
assert a == b, "gate: other spans changed"
d.save(OUT, garbage=3, deflate=True); print("wrote", OUT)
