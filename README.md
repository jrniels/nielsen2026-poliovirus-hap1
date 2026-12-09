# Analysis code: poliovirus infection of HAP1 cells

Code behind the figures in the manuscript. Sequencing data are in GEO: **GSE358446** (bulk RNA-seq) and **GSE358447** (scRNA-seq).

This repository holds code and small config only. Expression tables, count matrices, workbooks and placed figure PDFs are not included, so scripts that read them need the data placed under the same relative paths.

Paths are relative to the repository root. Run scripts from there.

## Figure build scripts (`figure work/`)

Each build script writes the figure named in the last column. Some numbers differ from the script name, because figures were renumbered.

| Script | Writes | Reads from `analysis/` |
|---|---|---|
| `main 8pt 20261120/build_fig1.py` | Figure 1 | none |
| `main 8pt 20261120/build_fig1_bB.py` | Figure 1 bB | none |
| `main 8pt 20261120/build_fig2.py` | Figure 2 (then `red-team fixes 20261208/strip_fig2a_hidden_text.py`) | none |
| `main 8pt 20261120/build_fig3.py` | Figure 3 (then `red-team fixes 20261208/swap_fig3a.py`) | none |
| `main 8pt 20261120/build_fig4.py` | Figure 4 | none |
| `main 8pt 20261120/build_fig6.py` | Figure 7 (base; then `red-team fixes 20261208/retitle_fig7.py`) | `analysis-scrna-seq/` (rg12, rc47, rc49, rg61 outputs) |
| `fig x 20261201/build_fig_x.py` | Figure 6 and Figure S4 | `analysis-scrna-seq/rg61_fig_x_20261201/` |
| `fig9 final 20261202/build_fig9_final.py` | Figure 10 | none |
| `Figure 5 final script 20261209/make_fig5.py` (with `build_fig5_base.py`) | Figure 5 | none; inputs from `fig5 auc refit/` and the Table S2 workbook, not included |
| `Figure 8 final script 20261209/make_fig8.py` | Figure 8 | none; edits a stored base PDF, not included |
| `S1 final script 20261209/make_s1.py` (with `build_s1_base.py`) | Figure S1 | none; inputs in `current/`, not included |
| `fig10 rebuild 20261119/build_fig10.py` | Figure 11 | none |
| `main 8pt 20261120/build_fig8.py` | Figure 9 | none |
| `supp 8pt 20261120/build_s2.py` | Figure S2 | none |
| `supp 8pt 20261120/build_s3.py` | Figure S3 | none |
| `supp 8pt 20261120/build_s4.py` | Figure S5 | none |
| `supp 8pt 20261120/build_s5.py` | Figure S6 | none |
| `supp 8pt 20261120/build_s6.py` | Figure S7 | none |
| `supp 8pt 20261120/supp8.py` | shared style and helpers, imported by the scripts above | |
| `fig6-8 remake/style.py` | shared style, imported by the Figure 7–9 scripts | |

Not in this repository: Figures 12 and 13. Each `final script` folder's README lists the base PDFs and inputs it needs.


Set `SUPP8_DISS` to the repository root, so `diss(...)` resolves to `analysis/`:

```bash
SUPP8_DISS="$(pwd)" python3 "figure work/main 8pt 20261120/build_fig6.py"
```

## Analysis code (`analysis/`)

- **`analysis-scrna-seq/`**: scRNA-seq analyses: QC and doublet removal, Sanity expression model runs, AUC gene selection, pseudobulk and limma/edgeR models, and per-cell tables. Each subfolder has a README with its steps.
- **`analysis-bulk-batch-bridge/`**: bulk RNA-seq batch correction (RUVs) and corrected values.
- **`analysis-bulk-normalization/`**: bulk library normalization and Figure 5 values from counts.

## Environment

Python: numpy, pandas, scipy, matplotlib, statsmodels, anndata, scanpy, openpyxl, xlsxwriter, pillow, pymupdf (see `requirements.txt`).

R: afex, edgeR, limma, lme4, lmerTest, RUVSeq, sctransform, Matrix.

Versions are not pinned.
