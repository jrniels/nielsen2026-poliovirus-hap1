#!/usr/bin/env python3
""": per-cell workbooks for any gene list, in the form collaborator opened for the 142 (../rg12_per_cell_tables_20261023/rg12_phase1.py):
genes as rows, one column per cell ("<sample_id> <barcode>"), one sheet per condition, raw counts and normalized as two workbooks.
Same 17,476 cells and values as the per-cell CSVs. Excel-sized: refuses more than 500 genes (500 x 3,485 cells is ~1.7 M cells a sheet).
  python 02_gene_workbook.py NAME GENE [GENE...] or python 02_gene_workbook.py NAME --file genes.txt
Check: every sheet read back equals the rows of the shipped expt3_protein_coding_raw_counts_<condition>.csv.gz for those genes.
"""
import sys, gzip, numpy as np, pandas as pd, anndata as ad

MS = "./"
RG12 = "../rg12_per_cell_tables_20261023/"
SHEETS = [("mock", "mock", "mock"), ("30 min", "30/0", "30min"), ("60 min", "60/0", "60min"), ("90 min", "60/30 guhcl", "90min"),
          ("60+30 min", "60/30 medium", "60+30min"), ("60+60 min", "60/60 medium", "60+60min")]
name, args = sys.argv[1], sys.argv[2:]
want = [l.strip() for l in open(args[1]) if l.strip()] if args[:1] == ["--file"] else args
a = ad.read_h5ad(MS + "expt3.h5ad")
F = pd.read_csv("../qc_floor_option3_20261012/expt3_cells_floor500.csv"); assert (F.obs_name.values == a.obs_names.values).all()
keep = F.keep_floor500.values; cond = a.obs["condition"].astype(str).values; sid = a.obs["sample_id"].astype(str).values
V = list(a.var_names)
missing = [g for g in want if g not in V]
genes = [g for g in dict.fromkeys(want) if g in V]
assert 0 < len(genes) <= 500, f"{len(genes)} genes: keep a workbook to 500 or fewer"
gi = [V.index(g) for g in genes]          # first occurrence, as the per-cell CSVs
print(f"{name}: {len(genes)} genes" + (f"; not in the data: {', '.join(missing)}" if missing else ""))

for layer, tag in (("counts", "raw_counts"), ("lognorm", "normalized")):
    out = f"expt3_{name}_per_cell_{tag}.xlsx"
    with pd.ExcelWriter(out, engine="xlsxwriter") as W:
        pd.DataFrame({"": [
            f"Per-cell expression, scRNA-seq experiment 3: {len(genes)} genes as rows, one column per cell, one sheet per condition.",
            "Cells: the 17,476 analysed cells. Columns are '<sample> <cell barcode>'; the sample gives condition and replicate (A/B).",
            "Values: " + ("molecules (UMIs) counted per gene per cell." if layer == "counts" else
                          "log(1 + counts per 10,000) per cell, the normalized values the AUC uses. Not Sanity values."),
            ("Requested but not in the data: " + ", ".join(missing)) if missing else "All requested genes are present."]}) \
            .to_excel(W, sheet_name="README", index=False, header=False)
        W.sheets["README"].set_column(0, 0, 130)
        for sheet, c, _ in SHEETS:
            m = keep & (cond == c)
            X = a.layers[layer][m][:, gi]; X = np.asarray(X.toarray() if hasattr(X, "toarray") else X)
            df = pd.DataFrame(X.T, index=genes, columns=[f"{s} {b}" for s, b in zip(sid[m], a.obs_names[m])])
            df = df.astype(int) if layer == "counts" else df.astype(float).round(6)
            df.index.name = "gene"; df.to_excel(W, sheet_name=sheet)
            W.sheets[sheet].freeze_panes(1, 1)
    print("wrote", out)

# check the raw-count workbook against the shipped CSVs, sheet by sheet
book = pd.read_excel(f"expt3_{name}_per_cell_raw_counts.xlsx", sheet_name=None, index_col=0)
for sheet, _, f in SHEETS:
    rows, want_set = {}, set(genes)
    with gzip.open(RG12 + f"expt3_protein_coding_raw_counts_{f}.csv.gz", "rt") as fh:
        cols = fh.readline().rstrip("\n").split(",")[1:]
        for line in fh:
            g, rest = line.split(",", 1)
            if g in want_set and g not in rows:
                rows[g] = np.array(rest.split(","), dtype=float)
    b = book[sheet]
    assert list(b.columns) == cols
    for g in rows:
        assert (b.loc[g].values == rows[g]).all(), (sheet, g)
    print(f"  {sheet:10s} {b.shape[1]:5d} cells; {len(rows)} genes equal the shipped raw-count CSV"
          + (f" ({len(genes) - len(rows)} not protein-coding, so not in it)" if len(rows) < len(genes) else ""))
