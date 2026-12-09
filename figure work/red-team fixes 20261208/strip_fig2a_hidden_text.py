#!/usr/bin/env python3
"""Figure 2A: remove invisible leftover text inside author's BioRender export: the Roboto labels at 0.36-0.38 pt
of a tiny heatmap icon (an axis 0-25 and condition labels incl. "60+120", which is not a condition in this paper). The white
"N" at 0.85 pt is kept: it is the nitrogen label of the guanidine molecule icon, part of the drawing. Text-only redaction of those spans' boxes;
images and line art are kept. Gate: every other span survives; the only render change is inside the icon's box.
usage: strip_fig2a_hidden_text.py <in Figure 2.pdf> <out Figure 2.pdf>"""
import sys, pymupdf, numpy as np
SRC, OUT = sys.argv[1:3]
def spans(p):
    return [(s["font"], round(s["size"], 2), "".join(c["c"] for c in s["chars"]), pymupdf.Rect(s["bbox"]))
            for b in p.get_text("rawdict")["blocks"] if b["type"] == 0 for l in b["lines"] for s in l["spans"]]
def render(p): pix = p.get_pixmap(dpi=300); return np.frombuffer(pix.samples, np.uint8).reshape(pix.height, pix.width, pix.n)
d = pymupdf.open(SRC); p = d[0]
before = spans(p); img0 = render(p)
hidden = [s for s in before if "Roboto" in s[0] and s[1] < 0.5]
assert len(hidden) == 12 and "60+120" in [s[2] for s in hidden], hidden
for s in hidden: p.add_redact_annot(s[3] + (-0.2, -0.2, 0.2, 0.2))
p.apply_redactions(images=pymupdf.PDF_REDACT_IMAGE_NONE, graphics=pymupdf.PDF_REDACT_LINE_ART_NONE, text=pymupdf.PDF_REDACT_TEXT_REMOVE)
after = spans(p)
key = lambda s: (s[0], s[1], s[2])
assert sorted(map(key, after)) == sorted(key(s) for s in before if s not in hidden), "other text changed"
diff = np.abs(render(p).astype(int) - img0.astype(int))
ys, xs = np.nonzero(diff.max(axis=2)); assert len(ys) and (xs.max() * 72 / 300 < 70 and ys.min() * 72 / 300 > 148), "render changed outside the icon"
print("hidden spans removed:", len(hidden), "| render max pixel diff:", diff.max(), "| pixels differing:", int((diff.max(axis=2) > 0).sum()))
d.save(OUT, garbage=3, deflate=True)
