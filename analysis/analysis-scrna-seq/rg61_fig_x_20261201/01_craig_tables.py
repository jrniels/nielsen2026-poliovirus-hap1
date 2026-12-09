#!/usr/bin/env python3
""" step 1: collaborator's Table SX (docx) and Table X (PDF) as CSVs, so his numbers can be compared with ours by script.
Table SX: every gene row -> four folds, star (q < 0.05 either direction) and bold (significant and > 2-fold) per column.
Table X: pdftotext -layout; the three interval columns are fixed character ranges on the page.
  /opt/homebrew/bin/python3 -I 01_craig_tables.py | tee 01_craig_tables.out.txt
"""
import csv, re, subprocess, zipfile
import xml.etree.ElementTree as ET

C = "./from Craig and Mohamad/Table_X_and_Fig_X 20261201/"
W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"

# ---- Table SX
root = ET.fromstring(zipfile.ZipFile(C + "SuppToTable1_67_gene_expression.docx").read("word/document.xml"))
COLS = ["60", "60+30", "60+60", "6h"]
rows, group = [], None
for tbl in root.iter(W + "tbl"):
    for tr in tbl.iter(W + "tr"):
        cells = []
        for tc in tr.findall(W + "tc"):
            txt, bold = "", False
            for r in tc.iter(W + "r"):
                t = "".join(x.text or "" for x in r.iter(W + "t"))
                rpr = r.find(W + "rPr")
                b = rpr is not None and rpr.find(W + "b") is not None and rpr.find(W + "b").get(W + "val") not in ("0", "false")
                if t.strip() and b and t.strip() != "*":
                    bold = True
                txt += t
            cells.append((txt.strip(), bold))
        if len(cells) == 1 or (len(cells) > 1 and all(not c[0] for c in cells[1:])):
            if cells[0][0]:
                group = cells[0][0]
            continue
        if len(cells) != 6 or cells[0][0] in ("Gene", ""):
            continue
        rec = {"gene": cells[0][0], "group": group}
        for k, (txt, b) in zip(COLS, cells[2:]):
            m = re.match(r"^([0-9.]+)\s*(\*?)$", txt)
            assert m, (cells[0][0], txt)
            rec["fold_" + k] = float(m.group(1)); rec["star_" + k] = bool(m.group(2)); rec["bold_" + k] = b
        rows.append(rec)
genes = [r["gene"] for r in rows]
assert len(genes) == len(set(genes)) == 67, len(genes)
with open("craig_table_sx.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print("Table SX: %d genes in %d groups; bold cells %d; starred cells %d" % (len(rows), len({r['group'] for r in rows}),
      sum(r["bold_" + k] for r in rows for k in COLS), sum(r["star_" + k] for r in rows for k in COLS)))

# ---- Table X
txt = subprocess.run(["pdftotext", "-layout", C + "Table1_Nielsen_Host_Gene_Expression_67greaterthan2fold.pdf", "-"],
                     capture_output=True, text=True, check=True).stdout.splitlines()
start = next(i for i, l in enumerate(txt) if l.startswith("Immediate early response"))
end = next(i for i, l in enumerate(txt) if l.startswith("Fold above matched mock"))
B = [(35, 83), (83, 134), (134, 400)]          # character ranges of the three interval columns
out = []
for l in txt[start:end]:
    if not l.strip():
        continue
    lab = l[:35].strip()
    if lab and lab[0].isupper() and not lab.isupper() and (out == [] or not lab[0].islower()):
        pass
    for j, (a, b) in enumerate(B):
        for gname in l[a:b].split():
            if gname != "–":
                out.append((j, gname))
# groups from Table SX (Table X uses the same 11 groups); assign each Table X gene to its SX group
grp = {r["gene"]: r["group"] for r in rows}
IV = ["60", "60+30 and 60+60", "6h"]
tx = sorted({(grp.get(g, "?"), IV[j], g) for j, g in out})
assert all(t[0] != "?" for t in tx), [t for t in tx if t[0] == "?"]
with open("craig_table_x.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["group", "interval", "gene"]); w.writerows(tx)
for iv in IV:
    print("Table X %-16s %d genes" % (iv, sum(1 for t in tx if t[1] == iv)))
print("Table X genes in any interval: %d" % len({t[2] for t in tx}))
