"""Swap author's re-exported BioRender panel (ms 3a.svg, 2026-12-08) into the placed Figure 3.pdf.
1. Map the vector's embedded families (Arial / Arial-bold /...) to Arial + weight/style so rsvg-convert keeps bold.
2. rsvg-convert to PDF (712.5 x 502.5 pt, same artboard as the old 3A).
3. Point the placed panel-A wrapper form (Matrix.3385, the old placement) at the new art. Nothing else on the page changes.
Usage: python3 swap_fig3a.py "ms 3a.svg" "Figure 3.pdf" out.pdf"""
import re, subprocess, sys, tempfile, os, fitz
svg, placed, out = sys.argv[1:4]
s = open(svg, encoding='utf8').read()
s = re.sub(r'@font-face\s*\{[^}]*\}', '', s)
M = {'Arial-bold-italic': ('bold', 'italic'), 'Arial-bold': ('bold', 'normal'), 'Arial-italic': ('normal', 'italic'), 'Arial': ('normal', 'normal')}
s = re.sub(r'font:\s*([\d.]+)px\s*&quot;([A-Za-z-]+)&quot;',
           lambda m: 'font-family:Arial;font-weight:%s;font-style:%s;font-size:%spx' % (*M[m.group(2)], m.group(1)), s)
s = re.sub(r'font-family="(Arial[-a-z]*)"', 'font-family="Arial"', s)
tmp = tempfile.mkdtemp(); fsvg = os.path.join(tmp, 'a.svg'); fpdf = os.path.join(tmp, 'a.pdf')
open(fsvg, 'w', encoding='utf8').write(s)
subprocess.run(['rsvg-convert', '-f', 'pdf', fsvg, '-o', fpdf], check=True)
d = fitz.open(placed); n = fitz.open(fpdf)
# the wrapper form drawing old 3A: Matrix [.3385 0 0.3385 14.4 441.92518], child /Fm1
wrap = [x for x in range(1, d.xref_length()) if '.3385 0 0 .3385' in (d.xref_object(x) or '')]
assert len(wrap) == 1, wrap
d.insert_pdf(n); tp = d[-1]
cont = b''.join(d.xref_stream(x) for x in tp.get_contents())
res = d.xref_get_key(tp.xref, 'Resources')[1]
nx = d.get_new_xref()
d.update_object(nx, f"<< /Type /XObject /Subtype /Form /BBox [ 0 0 {tp.rect.width} {tp.rect.height} ] /Matrix [ 1 0 0 1 0 0 ] /Resources {res} >>")
d.update_stream(nx, cont)
d.xref_set_key(wrap[0], 'Resources/XObject/Fm1', f'{nx} 0 R')
d.delete_page(-1)
d.save(out, garbage=3, deflate=True)
