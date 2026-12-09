# Figure 8

Edits a stored base PDF, shipped in `data/sources/`. The script that made the base (`build_fig7`) is not in this repository.

- Base: `data/sources/Figure 8 (build_fig7 output, 12-03).pdf`, the 3 December output of the Figure 8 build. The current build script no longer reproduces it: one column is 1 pt off, and one label wraps differently. So the base is kept as a file.
- `make_fig8.py`: changes the heading "immediate early" to "immediate-early" (Arial Bold 9 pt). The script checks that every other text span is unchanged. Against the placed Figure 8 (3 December), the text differs only in that heading; 0.30% of pixels differ at 100 dpi, all near it.
- Run from the repository root: `python3 "figure work/Figure 8 final script 20261209/make_fig8.py"`. It writes `Figure 8.pdf` in this folder.

Needs: pymupdf and Arial Bold (path set by `NIELSEN_FONT_BOLD`, default the macOS system font).

Source: `figure work/Figure 8 final script 20261209/`.
