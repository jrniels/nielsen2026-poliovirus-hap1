# Figure 5

Builds the placed Figure 5 (AUC version), then changes one heading.

- `build_fig5_base.py`: the Figure 5 build in AUC mode. Its text matches the placed page (3 December version) before the heading edit. 0.8% of pixels differ at 600 dpi; the cause is not traced.
- `make_fig5.py`: runs the base build, then changes the heading "Immediate early" to "Immediate-early" (Arial Bold 8 pt). It checks that every other text span is unchanged.
- Run from the repository root: `python3 "figure work/Figure 5 final script 20261209/make_fig5.py"`. It writes `Figure 5.pdf` here and keeps the base PDF in `base/`.

Inputs (in `data/`): `inputs/fig5 auc refit/fig5_auc_classes.tsv` and `tables/Table S2 - temporally resolved genes.xlsx` (the superseded workbook with sheet "AUC comparison", which the placed page was built from).

Needs: matplotlib, pymupdf, openpyxl, numpy, scipy, pandas, and Arial Bold (`NIELSEN_FONT_BOLD`, default the macOS system font).

Source: `figure work/Figure 5 final script 20261209/`.
