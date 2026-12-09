# Figure S1

- `build_s1_base.py`: a copy of the Figure S1 build, with the save path set to this folder. It reads the data workbooks `data/figures/Figure S1/Figure S1 data.xlsx` and `data/figures/Figure 02/Figure 2 data.xlsx` and the cell tables in `data/inputs/`. Its output differs from the 4 December build by 18,283 px at 300 dpi. The text is identical.
- `make_s1.py`: runs the base build, then (a) changes the strip label "> 10% mtRNA" to "≥ 10% mtRNA" (Arial 8 pt), and (b) moves the eight rotated axis labels by a fitted constant of −0.579 pt in x.
- Known residuals: against the placed page, the text matches exactly. The rotated labels sit within 0.6 pt, and the cause is not known. The residual against the placed page is 14,091 px at 600 dpi. All of it is in the axis-label column (x < 60 pt) and at the two strip lines, where the text was redrawn. Positions match to 0.001 pt.
- Run from the repository root: `python3 "figure work/S1 final script 20261209/make_s1.py"`. It writes `Figure S1.pdf` here and keeps the base PDF in `base/`.

Needs: matplotlib, pymupdf, pandas, openpyxl, numpy, and Arial (`NIELSEN_FONT`, default the macOS system font).

Source: `figure work/S1 final script 20261209/`.
