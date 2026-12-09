"""One-page explainer of the batch correction, for collaborator: the plot is drawn from library_scores.csv (01_bridge_check.py),
inserted into explainer/template.html, and printed to a US Letter PDF by headless Chrome.

  python3 05_explainer.py
Writes explainer/Bulk RNA-seq batch correction.html and.pdf. Every number in the text comes from 01_bridge_check.out.txt
or 03_corrected_values.out.txt (README.md lists them).
"""
import math
import os
import re
import subprocess

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "explainer")
NAME = "Bulk RNA-seq batch correction"
CHROME = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"

x = pd.read_csv(os.path.join(HERE, "library_scores.csv"), index_col=0)
v = x["score_vs_untreated"]
stem = pd.Series([re.sub(r"(?<=\d)[abc]$|_[abc]$", "", s) for s in x.index], index=x.index)
lysates = [k for k, g in stem.groupby(stem, sort=False) if len(g) > 1 and "untreated" not in k]
NICE = {"WT_HAP1_infection_no_serum_": "no serum ", "WT_infxn_supe_to_KO_": "supernatant → KO ",
        "WT_HAP1_infection_plus_serum_": "+serum "}
ORDER = ["WT_HAP1_infection_no_serum_60", "WT_HAP1_infection_no_serum_90", "WT_infxn_supe_to_KO_60",
         "WT_infxn_supe_to_KO_90", "WT_HAP1_infection_plus_serum_0", "WT_HAP1_infection_plus_serum_30",
         "WT_HAP1_infection_plus_serum_60", "WT_HAP1_infection_plus_serum_90"]
assert sorted(lysates) == sorted(ORDER)


def nice(k):
    for a, b in NICE.items():
        if k.startswith(a):
            return b + k[len(a):] + " min"


LO, HI = -0.15, 0.6
svg = ['<svg viewBox="0 0 720 244" role="img" aria-label="Technical score of each library: run 1 and the untreated '
       'libraries (stars, in run 2) sit near zero; run-2 treated libraries spread from 0 to 0.55; copies of one tube sit apart." '
       'xmlns="http://www.w3.org/2000/svg">']


def sx(val, x0, x1):
    return x0 + (val - LO) / (HI - LO) * (x1 - x0)


def dot(val, y, run, tip, x0, x1):
    c = "r1" if run == "JXW36Q" else "r2"
    r = 4 if c == "r1" else 3.6
    svg.append('<circle class="%s" cx="%.1f" cy="%.1f" r="%s"><title>%s: %.2f</title></circle>'
               % (c, sx(val, x0, x1), y, r, tip, val))


UNT = v[x.group == "run 2 untreated"]


def band(x0, x1):
    """Where the four untreated libraries sit (the scale's 0 is their mean, a reference point only)."""
    a, b = sx(UNT.min(), x0, x1), sx(UNT.max(), x0, x1)
    svg.append('<rect class="uband" x="%.1f" y="28" width="%.1f" height="176"/>' % (a, b - a))
    svg.append('<text class="lab" x="%.1f" y="24" text-anchor="middle">untreated</text>' % ((a + b) / 2))


def axis(x0, x1, y):
    svg.append('<line class="axis" x1="%d" x2="%d" y1="%d" y2="%d"/>' % (x0, x1, y, y))
    for t in (-0.1, 0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6):
        xt = sx(t, x0, x1)
        svg.append('<line class="axis" x1="%.1f" x2="%.1f" y1="%d" y2="%d"/>' % (xt, xt, y, y + 4))
        svg.append('<text class="lab" x="%.1f" y="%d" text-anchor="middle">%s</text>' % (xt, y + 16, "%.1f" % t))
    svg.append('<text class="lab" x="%.1f" y="%d" text-anchor="middle">technical score, before correction</text>' % ((x0 + x1) / 2, y + 31))


# left: every library
L0, L1 = 128, 352
svg.append('<text class="ttl" x="0" y="14">All 80 libraries</text>')
band(L0, L1)
def star(val, y, tip, x0, x1, ro=7.5, ri=3.1):
    """An untreated library: a solid five-point star in the run-2 colour."""
    cx = sx(val, x0, x1)
    pts = " ".join("%.1f,%.1f" % (cx + (ro, ri)[k % 2] * math.sin(k * math.pi / 5), y - (ro, ri)[k % 2] * math.cos(k * math.pi / 5))
                   for k in range(10))
    svg.append('<polygon class="r2 star" points="%s"><title>%s (untreated): %.2f</title></polygon>' % (pts, tip, val))


rows = [("Run 1 (22)", x.run == "JXW36Q", 70), ("Run 2 (58)", x.run == "QL68PM", 142)]
for name, sel, y in rows:
    svg.append('<text class="lab" x="%d" y="%d" text-anchor="end">%s</text>' % (L0 - 8, y + 4, name))
    for i, s in enumerate(s for s in v[sel].index if s not in UNT.index):
        dot(v[s], y + (-12, -6, 0, 6, 12)[i % 5], x.run[s], s, L0, L1)
for k, s in enumerate(UNT.sort_values().index):                 # drawn last, on top of the run-2 circles
    star(v[s], 142 + (-7, 7)[k % 2], s, L0, L1)
axis(L0, L1, 208)

# right: copies of one tube
R0, R1 = 490, 714
svg.append('<text class="ttl" x="372" y="14">Copies of one tube</text>')
band(R0, R1)
for j, k in enumerate(ORDER):
    y = 36 + j * 23
    libs = list(stem[stem == k].index)
    xs = [sx(v[s], R0, R1) for s in libs]
    svg.append('<line class="link" x1="%.1f" x2="%.1f" y1="%d" y2="%d"/>' % (min(xs), max(xs), y, y))
    svg.append('<text class="lab" x="%d" y="%d" text-anchor="end">%s</text>' % (R0 - 8, y + 4, nice(k)))
    for s in libs:
        dot(v[s], y, x.run[s], s, R0, R1)
axis(R0, R1, 208)
svg.append("</svg>")

page = open(os.path.join(OUT, "template.html"), encoding="utf-8").read()
assert page.count("{{AXIS_SVG}}") == 1
html = os.path.join(OUT, NAME + ".html")
open(html, "w", encoding="utf-8").write(page.replace("{{AXIS_SVG}}", "\n".join(svg)))
pdf = os.path.join(OUT, NAME + ".pdf")
subprocess.run([CHROME, "--headless=new", "--disable-gpu", "--no-pdf-header-footer", "--virtual-time-budget=8000",
                "--print-to-pdf=" + pdf, "file://" + html], check=True, capture_output=True)
print("wrote %s and %s" % (os.path.basename(html), os.path.basename(pdf)))
