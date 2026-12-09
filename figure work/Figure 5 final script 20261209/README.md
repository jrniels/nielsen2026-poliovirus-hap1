# Figure 5

Builds the placed Figure 5 (AUC version), with one heading edit.

- `build_fig5_base.py`: a copy of the Figure 5 build in AUC mode. Its output matches the placed page before the heading edit, at 0 px at 600 dpi.
- `make_fig5.py`: runs the base build, then changes the heading "Immediate early" to "Immediate-early" (Arial Bold 8 pt, centred on the old heading). The script checks that every other text span is unchanged. The output matches the placed page: 0 px at 600 dpi.
- Run: `python3 make_fig5.py`. It writes `Figure 5.pdf` and keeps the base PDF in `base/`.

Not in this repository: the input `fig5_auc_classes.tsv` and the Table S2 workbook (sheet "AUC comparison"). The script expects them beside the figure folder.

Needs: matplotlib, PyMuPDF, openpyxl, numpy, scipy, pandas. The font path is macOS Arial Bold.

Source: `figure work/Figure 5 final script 20261209/`.
