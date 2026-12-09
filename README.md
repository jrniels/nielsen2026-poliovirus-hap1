# Analysis and figure code: poliovirus infection of HAP1 cells

Code and derived data for the figures in Nielsen et al. (2026). Sequencing data: GEO **GSE358446** (bulk RNA-seq) and **GSE358447** (single-cell RNA-seq).

Figures 12 and 13 are not in this repository.

## Install

Python 3.12, tested on macOS. Pinned versions are in `requirements.txt`.

```bash
python3 -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt
```

Figures are set in Arial. On macOS the system fonts are found automatically. Elsewhere, set `NIELSEN_FONT` and `NIELSEN_FONT_BOLD` to Arial and Arial Bold files. Without Arial, text is set in a substitute font and outputs will differ.

## Data

`data/` holds the derived inputs the figure builds read (about 67 MB). Paths are relative to the repository root; set `NIELSEN_DATA` to use another folder.

- `figures/<figure>/`: figure workbooks (plotted values and source data).
- `inputs/`: CSV, TSV and JSON tables that the builds read.
- `analysis/`: outputs of the analysis scripts that the builds read.
- `sources/`: placed PDFs used as bases for Figures 1 to 3, and the stored base for Figure 8.
- `tables/`: the Table S2 workbook used by Figure 5.

**Raw counts are not included.** The workbooks keep their sheets, but the gene-level raw-count sheets are blank: Figure 3 `raw`, Figure 4 `raw - UMI counts per cell`, Figure 11 `raw counts (42,852 genes)`, Figure S3 `raw - per-sample sums`, and Figures S6 and S7 `raw - counts`. Download the counts from GEO GSE358446 and GSE358447.

Not included: the Cell Ranger outputs and `.h5ad` objects that `analysis/` starts from (they expect a `raw/` folder); the BioRender drawings (`ms 1a.svg`, `ms 1c.svg`, `ms 3a.svg`); placed PDFs.

## Rebuild a figure

To rebuild everything that can be built, run `./rebuild_all.sh [python]` from the repository root. It writes each figure to `output/` and each log to `output/logs/`.

To run one figure, use its command below from the repository root. Builds write into their own folder; chained steps write to `output/`.

| Figure | Command | Status |
|---|---|---|
| 1 | `figure work/main 8pt 20261120/build_fig1.py` | Not rebuildable: needs the BioRender drawings |
| 2 | `python3 figure work/main 8pt 20261120/build_fig2.py` then `python3 "figure work/red-team fixes 20261208/strip_fig2a_hidden_text.py" "figure work/main 8pt 20261120/Figure 2.pdf" output/Figure 2.pdf` | Rebuilt |
| 3 | `python3 figure work/main 8pt 20261120/build_fig3.py` | Partial: panel A is the pre-12-08 art, which needs `ms 3a.svg` |
| 4 | `python3 figure work/main 8pt 20261120/build_fig4.py` | Rebuilt |
| 5 | `python3 "figure work/Figure 5 final script 20261209/make_fig5.py"` | Rebuilt (see caveats) |
| 6 and S4 | `python3 "figure work/fig x 20261201/build_fig_x.py"` | Rebuilt |
| 7 | `python3 figure work/main 8pt 20261120/build_fig6.py` then `python3 "figure work/red-team fixes 20261208/retitle_fig7.py" "figure work/main 8pt 20261120" output/` | Rebuilt |
| 8 | `python3 "figure work/Figure 8 final script 20261209/make_fig8.py"` | Rebuilt (see caveats) |
| 9 | `python3 figure work/main 8pt 20261120/build_fig8.py` | Rebuilt |
| 10 | `python3 "figure work/fig9 final 20261202/build_fig9_final.py"` | Rebuilt |
| 11 | `python3 "figure work/fig10 rebuild 20261119/build_fig10.py"` | Rebuilt |
| S1 | `python3 "figure work/S1 final script 20261209/make_s1.py"` | Rebuilt (see caveats) |
| S2 | `python3 "figure work/supp 8pt 20261120/build_s2.py"` | Rebuilt |
| S3 | `python3 "figure work/supp 8pt 20261120/build_s3.py"` | Rebuilt |
| S5 | `python3 "figure work/supp 8pt 20261120/build_s4.py"` | Rebuilt |
| S6 | `python3 "figure work/supp 8pt 20261120/build_s5.py"` | Rebuilt |
| S7 | `python3 "figure work/supp 8pt 20261120/build_s6.py"` | Not rebuildable: needs the raw counts |

Script names carry the numbering of their first version. Figure 9 is written by `build_fig8.py`, and Figure 11 by `build_fig10.py`.

## Caveats

- **Figure 5.** The build ends with one heading edit ("Immediate early" to "Immediate-early"), so its text differs from the placed page by that heading only. 1.3% of pixels differ at 600 dpi; the cause is not traced.
- **Figure 8.** The script edits a stored base PDF, `data/sources/Figure 8 (build_fig7 output, 12-03).pdf`. The script that made that base is not in this repository. The text differs by the heading only.
- **Figure S1.** The script moves the rotated axis labels by a fitted offset. Of 179 text spans matched to the placed page, the median offset is 0.09 pt. Four spans are more than 0.6 pt off, the largest 1.3 pt ("barcodes"). The cause of the residual is not known.
- **Figures 2, 3 and 7.** The placed PDFs (2 to 6 December) predate the 8 December red-team edits. The rebuilds include those edits, so they differ from the placed files.

## Check against the placed figures

Rebuilt from commit 6a6f73e in a fresh clone and a fresh venv. Text is compared as extracted text per page. Pixels are compared at 100 dpi.

| Figure | Text | Pixels differing |
|---|---|---|
| 2 | differs (hidden text removed) | 1.03% |
| 3 (without panel A swap) | same | 0.90% |
| 4 | same | 0.59% |
| 5 | differs (heading) | 2.52% |
| 6 | same | 1.48% |
| S4 | same | 1.87% |
| 7 | differs (retitle) | 4.25% |
| 8 | differs (heading) | 0.30% |
| 9 | same | 1.87% |
| 10 | same | 1.75% |
| 11 | same | 1.40% |
| S1 | differs (label text and order) | 1.10% |
| S2 | same | 0.18% |
| S3 | same | 2.52% |
| S5 | same | 2.57% |
| S6 | same | 1.61% |

No rebuilt figure is pixel-identical to its placed PDF. The cause of the pixel differences is not known.

## Analysis code

`analysis/` has the scripts behind the derived data, one folder per step. Scripts read `raw/` (not included) and write into their folders. Run them from the repository root.
