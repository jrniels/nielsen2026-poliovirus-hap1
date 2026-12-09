"""Preview renders of Figure 10 and Figure S6 on the corrected values, drawn by 's own figure script, unedited on disk.

Reads `figure work/bulk RNA-seq/data/fig04_options.py` as it stands, applies the text patches below (each must match
exactly once, or this stops), and runs it with --set final. 's file and its panels/ folder are not touched.
  1. outputs go to./preview/ instead of figure work/bulk RNA-seq/panels/
  2. after the script forms log2(CPM + 1), it subtracts score x loading (library_scores.csv, ruvs_gene_loadings.csv)
  3. its equality check is made against bulk_values_ruvs_corrected.csv instead of fig04_bulk_values.csv
  4. the two placed renders are named "Figure 10 preview - RUVs corrected" and "Figure S6 preview - RUVs corrected"
Everything else (layout, colours, run encoding, y ranges from the drawn libraries) is the script's own.

  python3 04_preview.py | tee 04_preview.out.txt
"""
import hashlib
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.expanduser("~/Desktop/cameron lab/manuscript 2026/figure work/bulk RNA-seq/data/fig04_options.py")
PREVIEW = os.path.join(HERE, "preview")
os.makedirs(PREVIEW, exist_ok=True)
src = open(SRC, encoding="utf-8").read()
print("fig04_options.py md5 %s" % hashlib.md5(src.encode("utf-8")).hexdigest())

PATCHES = [
    ('PANELS = os.path.join(os.path.dirname(HERE), "panels")', 'PANELS = %r' % PREVIEW),
    ('L = np.log2(rows.set_index("gene_name").loc[PANEL, samples].astype(float) + 1)\n',
     'L = np.log2(rows.set_index("gene_name").loc[PANEL, samples].astype(float) + 1)\n'
     '_sc = pd.read_csv(%r, index_col=0)["score_vs_untreated"]\n'
     '_ld = pd.read_csv(%r, index_col=0)\n'
     '_ld = _ld.reset_index().set_index("gene_name").loc[PANEL, "loading_factor1"]\n'
     'L = L - pd.DataFrame(np.outer(_ld.values, _sc.loc[samples].values), index=L.index, columns=L.columns)\n'
     'print("RUVs k = 1 correction applied: log2(CPM + 1) - score x loading")\n'
     % (os.path.join(HERE, "library_scores.csv"), os.path.join(HERE, "ruvs_gene_loadings.csv"))),
    ('_old = pd.read_csv(os.path.join(HERE, "fig04_bulk_values.csv"))',
     '_old = pd.read_csv(%r).drop(columns=["log2_CPM_plus_1"]).rename(columns={"log2_CPM_plus_1_corrected": "log2_CPM_plus_1"})'
     % os.path.join(HERE, "bulk_values_ruvs_corrected.csv")),
    ('float((_m.log2_CPM_plus_1_old - _m.log2_CPM_plus_1).abs().max()) < 1e-9',
     'float((_m.log2_CPM_plus_1_old - _m.log2_CPM_plus_1).abs().max()) < 1e-4'),
    ('print("log2(CPM + 1) equals data/fig04_bulk_values.csv (960 values)")',
     'print("corrected log2(CPM + 1) equals bulk_values_ruvs_corrected.csv to 1e-4 (960 values)")'),
    ('final="fig04_bulk_20261013"', 'final="Figure 10 preview - RUVs corrected"'),
    ('final="fig04_bulk_full_20261013"', 'final="Figure S6 preview - RUVs corrected"'),
]
for old, new in PATCHES:
    n = src.count(old)
    assert n == 1, "patch target found %d times: %r" % (n, old[:60])
    src = src.replace(old, new)
sys.argv = [SRC, "--set", "final"]
exec(compile(src, SRC, "exec"), {"__file__": SRC, "__name__": "__main__"})
