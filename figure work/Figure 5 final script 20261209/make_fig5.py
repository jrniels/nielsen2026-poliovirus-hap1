#!/usr/bin/env python3
"""Figure 5 as placed (figures/Figure 05, 12-08).

Step 1, base: build_fig5_base.py (an unchanged copy of main 8pt 20261120/build_fig5.py) run in its AUC mode. Its inputs:
  fig5 auc refit/fig5_auc_classes.tsv
  figures/Tables/archive/superseded 20261128/Table S2 - temporally resolved genes.xlsx (the only Table S2 with an
  "AUC comparison" sheet; the current Table S2 has none)
  This build reproduces main 8pt 20261120/Figure 5.pdf pixel for pixel (before the 12-08 edit).
Step 2, edit: the header "Immediate early" -> "Immediate-early" (set in Arial Bold 8 pt, centred on the old header; the
  method of fixes/replace_span_text.py). Gate: every other text span must be unchanged.
Run: python3 make_fig5.py Writes: Figure 5.pdf beside this script (base kept in base/).
"""
import os, shutil, subprocess, sys, pymupdf
HERE = os.path.dirname(os.path.abspath(__file__))
W = os.path.dirname(HERE)  # figure work
TSV = os.path.join((os.environ.get("NIELSEN_DATA") or os.path.join(os.path.dirname(os.path.dirname(HERE)), "data")), "inputs", "fig5 auc refit", "fig5_auc_classes.tsv")
S2 = os.path.join((os.environ.get("NIELSEN_DATA") or os.path.join(os.path.dirname(os.path.dirname(HERE)), "data")), "tables", "Table S2 - temporally resolved genes.xlsx")
FONT = os.environ.get("NIELSEN_FONT_BOLD", "/System/Library/Fonts/Supplemental/Arial Bold.ttf")
OLD, NEW = "Immediate early", "Immediate-early"

# step 1: base build
subprocess.run([sys.executable, os.path.join(HERE, "build_fig5_base.py"), "auc", "/dev/null", TSV, os.path.abspath(S2)],
               cwd=HERE, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
os.makedirs(os.path.join(HERE, "base"), exist_ok=True)
BASE = os.path.join(HERE, "base", "Figure 5 (build_fig5 auc, pre-edit).pdf")
shutil.move(os.path.join(HERE, "Figure 5.pdf"), BASE)
for ext in ("png", "svg"): os.remove(os.path.join(HERE, "Figure 5." + ext))

# step 2: header edit
d = pymupdf.open(BASE); p = d[0]
def spans(): return [s for b in p.get_text("dict")["blocks"] if b["type"] == 0 for l in b["lines"] for s in l["spans"]]
before = spans()
hit = [s for s in before if s["text"] == OLD]; assert len(hit) == 1, len(hit)
s = hit[0]; assert s["font"] == "Arial-BoldMT", s["font"]
x0, y0, x1, y1 = s["bbox"]
p.add_redact_annot(pymupdf.Rect(x0 + 0.2, y0 + 1, x1 - 0.2, y1 - 1))
p.apply_redactions(images=pymupdf.PDF_REDACT_IMAGE_NONE, graphics=pymupdf.PDF_REDACT_LINE_ART_NONE, text=pymupdf.PDF_REDACT_TEXT_REMOVE)
p.insert_font(fontname=s["font"], fontfile=FONT)
w = pymupdf.Font(fontfile=FONT).text_length(NEW, fontsize=s["size"])
x = (s["bbox"][0] + s["bbox"][2]) / 2 - w / 2
c = s["color"]
p.insert_text((x, s["origin"][1]), NEW, fontsize=s["size"], fontname=s["font"], color=tuple(((c >> k) & 255) / 255 for k in (16, 8, 0)))
norm = lambda t: t.replace("\xa0", " ").replace("\xad", "-")
key = lambda t: (norm(t["text"]), round(t["bbox"][0], 1), round(t["bbox"][1], 1))
a = sorted(key(t) for t in before if norm(t["text"]) != OLD)
b = sorted(key(t) for t in spans() if norm(t["text"]) != NEW)
assert a == b, "gate: other spans changed"
d.save(os.path.join(HERE, "Figure 5.pdf"), garbage=3, deflate=True); print("wrote Figure 5.pdf")
