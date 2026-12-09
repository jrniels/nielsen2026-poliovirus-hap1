# Figure 8

Edits a stored base PDF. The base is not rebuilt by code in this repository.

- Base: `base/Figure 8 (build_fig7 output, 12-03).pdf`, the 3 December output of the Figure 8 build. Not in this repository. The current build script no longer reproduces it: one column is 1 pt off, and one label wraps differently. So the base is kept as a file.
- `make_fig8.py`: changes the heading "immediate early" to "immediate-early" (Arial Bold 9 pt). The script checks that every other text span is unchanged. The output matches the placed page: 0 px at 600 dpi.
- Run: `python3 make_fig8.py`. It writes `Figure 8.pdf`.

Needs: PyMuPDF and the base PDF. The font path is macOS Arial Bold.

Source: `figure work/Figure 8 final script 20261209/`.
