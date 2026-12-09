#!/usr/bin/env python3
""" step 4a: copy the placed values that steps 4-5 compare against out of collaborator's shared workbooks (read only) into CSVs here.
Fig 5 'Classes' (11,908 tested genes, q values and classes) and Table S1 'fold changes' (the 142 genes of Fig 3).
  ~/Library/jupyterlab-desktop/jlab_server/bin/python3 -I 04a_export_placed.py | tee 04a_export_placed.out.txt
"""
import openpyxl, pandas as pd
ROOT = "~/Library/CloudStorage/OneDrive2-UniversityofNorthCarolinaatChapelHill/Nielsen 2026 current figures/"
def sheet(f, s):
    r = list(openpyxl.load_workbook(ROOT + f, read_only=True, data_only=True)[s].iter_rows(values_only=True))
    return pd.DataFrame(r[1:], columns=r[0]).dropna(how="all")
c = sheet("Figure 05/data curated for craig/Figure 5 data.xlsx", "Classes")
c.to_csv("input_fig5_classes_placed.csv", index=False)
print("Fig 5 Classes: %d genes; %s" % (len(c), c["AUC class"].fillna("None").value_counts().to_dict()))
t = sheet("Tables/Table S1 - the 142 genes.xlsx", "fold changes")
t.to_csv("input_table_s1_fold_changes_placed.csv", index=False)
print("Table S1 fold changes: %d genes; columns %s" % (len(t), list(t.columns)))
# the protein-coding universe of Figs 3 and 5 (the 18,902 genes of the Fig S3 / Fig 5 per-sample sheets), as
SC = "./analysis/analysis-scrna-seq/"
pc = pd.read_csv(SC + "expt1_per_cell_tables_20261025/expt1_full_raw_counts_mock_hydantoin.csv.gz", usecols=[0]).iloc[:, 0]
pc = pc[pc != "PV_genome"]; assert len(pc) == 18902
ps = sheet("Figure 05/data curated for craig/Figure 5 data.xlsx", "Per-sample AUC")["Gene"]
assert set(ps) == set(pc), (len(set(ps) ^ set(pc)))
pc.to_frame("gene").to_csv("input_protein_coding_genes.csv", index=False)
print("protein-coding universe: %d genes, identical to Fig 5's 'Per-sample AUC' gene column" % len(pc))
