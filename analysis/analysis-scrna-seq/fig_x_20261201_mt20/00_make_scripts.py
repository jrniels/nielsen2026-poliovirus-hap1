#!/usr/bin/env python3
""": the co-author's three steps at a chosen mtRNA cutoff. 2026-12-06.
Writes 07_depth_matched_auc.py, 02_auc_6h_limma.R and 08_auc_6h_limma_depth_matched.R here, each a copy of
../fig_x_20261201/'s script (md5-gated) with only the substitutions below, each asserted to occur exactly once:
  07 the mt cut `mt < 10` reads MT_MAX from the environment; CELLS holds the expected cells at 10% ('s) and at 20% (the
      10-26 _mt20 tables' cells_per_condition_mt20.csv); the table it checks against is REF_EXPT1_TABLE from the environment.
  02 its input, the co-author's per-sample AUC table, is REF_EXPT1_TABLE from the environment.
  08 unchanged.
Run each in check10/ (MT_MAX=10, the co-author's own table: must reproduce the 10% outputs) and in mt20/ (MT_MAX=20, the 20% table).
  /opt/homebrew/bin/python3 -I 00_make_scripts.py
"""
import hashlib, os

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "../fig_x_20261201/")
MD5 = {"07_depth_matched_auc.py": "1a7310d3be3a060dae765cc108113df2", "02_auc_6h_limma.R": "5100e1d8cb669c7ed8f0a43aea3abdfc",
       "08_auc_6h_limma_depth_matched.R": "e513b1605a84372efb7e05ba3bcd4eaa"}
SUB = {
    "07_depth_matched_auc.py": [
        ('import numpy as np, pandas as pd, scanpy as sc, scipy.sparse as sp\n',
         'import os\nimport numpy as np, pandas as pd, scanpy as sc, scipy.sparse as sp\nMT = int(os.environ["MT_MAX"])  # MT_REF\n'),
        ('CELLS = {"mock_hyd_a": 993, "mock_hyd_c": 1451, "PV-UnaG_hiMOI_Hyd_A": 998, "PV-UnaG_hiMOI_Hyd_B": 1270, "PV-UnaG_hiMOI_Hyd_C": 1140}',
         'CELLS = {10: {"mock_hyd_a": 993, "mock_hyd_c": 1451, "PV-UnaG_hiMOI_Hyd_A": 998, "PV-UnaG_hiMOI_Hyd_B": 1270, "PV-UnaG_hiMOI_Hyd_C": 1140},\n'
         '         20: {"mock_hyd_a": 996, "mock_hyd_c": 1456, "PV-UnaG_hiMOI_Hyd_A": 1451, "PV-UnaG_hiMOI_Hyd_B": 1816, "PV-UnaG_hiMOI_Hyd_C": 1573}}[MT]  # MT_REF'),
        ('k = (tot < 70000) & (mt < 10)', 'k = (tot < 70000) & (mt < MT)'),
        ('ref = pd.read_csv(SC + "fig6_moderated_t_20261120/auc_per1000_all_genes_expt1.csv", index_col=0)',
         'ref = pd.read_csv(os.environ["REF_EXPT1_TABLE"], index_col=0)  # MT_REF'),
    ],
    "02_auc_6h_limma.R": [
        ('E <- as.matrix(read.csv("../fig6_moderated_t_20261120/auc_per1000_all_genes_expt1.csv", row.names = 1, check.names = FALSE))',
         'E <- as.matrix(read.csv(Sys.getenv("REF_EXPT1_TABLE"), row.names = 1, check.names = FALSE))  # MT_REF'),
    ],
    "08_auc_6h_limma_depth_matched.R": [],
}
HEAD = {".py": "# copy, made by 00_make_scripts.py from ../fig_x_20261201/%s (md5 %s)\n",
        ".R": "# copy, made by 00_make_scripts.py from ../fig_x_20261201/%s (md5 %s)\n"}
for name, subs in SUB.items():
    txt = open(SRC + name).read()
    h = hashlib.md5(txt.encode()).hexdigest()
    assert h == MD5[name], "source changed on disk: " + name
    for a, b in subs:
        assert txt.count(a) == 1, (name, a[:60])
        txt = txt.replace(a, b)
    ext = os.path.splitext(name)[1]
    if txt.startswith("#!"):
        first, rest = txt.split("\n", 1)
        txt = first + "\n" + HEAD[ext] % (name, h) + rest
    else:
        txt = HEAD[ext] % (name, h) + txt
    out = os.path.join(HERE, name)
    with open(out, "w") as f:
        f.write(txt)
    assert os.path.getsize(out) == len(txt.encode())
    print("%s: %d substitutions; source md5 %s" % (name, len(subs), h))
