"""Shared style for the Fig 6-8 remakes. Import from both agents' scripts so the figures agree."""
import matplotlib
from matplotlib.colors import LinearSegmentedColormap
import matplotlib.patheffects as pe
RC = {"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 7,
      "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6,
      "pdf.fonttype": 42, "svg.fonttype": "none", "xtick.labelsize": 6, "ytick.labelsize": 6}
# condition colours: mock / 60 / 60+60 as Figs 2-3 (magma); 6 h stock 1 is a different experiment, so its own hue
COND = {"Mock": "#FCFDBF", "60": "#DE4968", "60+60": "#000004", "6 h": "#1a9850"}
COND_ORDER = ["Mock", "60", "60+60", "6 h"]
def stroke(lw):  # Figs 2-3 draw every condition line with a thin black outline (needed for pale mock)
    return [pe.Stroke(linewidth=lw + 0.55, foreground="black"), pe.Normal()]
# regulators (networks 6B, 7A); hues chosen not to reuse Fig 5's class colours or the condition colours
REG = {"FOS/JUN (AP-1)": "#0f6e78", "FOS": "#0f6e78", "JUN": "#9c6b00", "EGR1": "#8e2c48", "IER2": "#555555"}
# diverging map for log2 relative RNA heatmaps (blue - white - pink, as Fig 4's fixed-effect heatmap)
DIV = LinearSegmentedColormap.from_list("house_div", ["#1f78b4", "#ffffff", "#d6336c"])
UNTESTED = "#d9d9d9"
DIVIDER = dict(color="0.25", lw=0.7, ls=":")   # dotted divider between Expt3 samples and the 6 h (Expt1) samples
