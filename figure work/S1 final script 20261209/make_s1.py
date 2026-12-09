#!/usr/bin/env python3
"""Figure S1 as placed (current/Figure S1, 12-08).

Step 1, base: build_s1_base.py (copy of main/supp 8pt 20261120/build_s1.py, with the save path fixed to this folder). It
reads current/Figure S1/data curated for craig/Figure S1 data.xlsx, current/Figure 02/data curated for craig/Figure 2
data.xlsx and the analysis files; those inputs are live, so a change to them changes the base. Output kept in base/.
Step 2, edits made on 12-08 (the placed page):
  a. strip label "> 10% mtRNA" -> "≥ 10% mtRNA" (same origin, Arial 8 pt).
  b. the four rotated axis labels (Scrublet doublet score; % mitochondrial RNA per cell, x3; cells) sit 0.579 pt further left
     in the placed page than the script puts them. The offset is the same for every label. Its cause is not known; it is
     applied here as a measured constant.
Run: python3 make_s1.py Writes: Figure S1.pdf beside this script (base kept in base/).
"""
import os, shutil, subprocess, sys, pymupdf
HERE = os.path.dirname(os.path.abspath(__file__))
FONT = "/System/Library/Fonts/Supplemental/Arial.ttf"
ROT_DX = -0.579
ROT_TEXTS = {"Scrublet doublet score", "% mitochondrial RNA", "per cell", "cells"}

subprocess.run([sys.executable, os.path.join(HERE, "build_s1_base.py")], cwd=HERE, check=True,
               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
os.makedirs(os.path.join(HERE, "base"), exist_ok=True)
BASE = os.path.join(HERE, "base", "Figure S1 (build_s1 output, pre-edit).pdf")
shutil.move(os.path.join(HERE, "Figure S1.pdf"), BASE)
for ext in ("png", "svg"): os.remove(os.path.join(HERE, "Figure S1." + ext))

d = pymupdf.open(BASE); p = d[0]
def spans(): return [dict(s, dir=l["dir"]) for b in p.get_text("dict")["blocks"] if b["type"] == 0 for l in b["lines"] for s in l["spans"]]
edits = []
for s in spans():
    if s["text"] == "> 10% mtRNA":
        edits.append(("strip", s, "≥ 10% mtRNA", s["origin"]))
    elif s["text"] in ROT_TEXTS and abs(s["dir"][1]) > 0.9:
        edits.append(("rot", s, s["text"], (s["origin"][0] + ROT_DX, s["origin"][1])))
assert sum(e[0] == "strip" for e in edits) == 2 and sum(e[0] == "rot" for e in edits) == 8, [e[0] for e in edits]
for kind, s, new, origin in edits:
    x0, y0, x1, y1 = s["bbox"]
    p.add_redact_annot(pymupdf.Rect(x0 + 0.2, y0 + 0.2, x1 - 0.2, y1 - 0.2))
p.apply_redactions(images=pymupdf.PDF_REDACT_IMAGE_NONE, graphics=pymupdf.PDF_REDACT_LINE_ART_NONE, text=pymupdf.PDF_REDACT_TEXT_REMOVE)
for kind, s, new, origin in edits:
    c = s["color"]; col = tuple(((c >> k) & 255) / 255 for k in (16, 8, 0))
    p.insert_text(origin, new, fontsize=s["size"], fontname="ArialMT", fontfile=FONT, color=col, rotate=90 if kind == "rot" else 0)
d.save(os.path.join(HERE, "Figure S1.pdf"), garbage=3, deflate=True); print("wrote Figure S1.pdf")
