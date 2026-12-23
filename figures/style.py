"""Common style of the manuscript figures: sizes, fonts, colours. Import before drawing."""
import matplotlib as mpl
mpl.use("Agg")
mpl.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8,
    "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
    "axes.linewidth": 0.6, "lines.linewidth": 1.0, "lines.markersize": 3.5,
    "xtick.direction": "out", "ytick.direction": "out", "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
    "mathtext.fontset": "stix", "font.family": "STIXGeneral",
    "savefig.dpi": 400, "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
})
COLW, TEXTW = 3.375, 7.0                      # inches: one column, two columns
INK, GREY = "#14213D", "#6B6B6B"
C_Y, C_V = "#1F6F78", "#B04A12"               # below / above the plateau
C_P, C_Q, C_T = "#2B5F9E", "#7A4E9B", INK      # Potts, quadrupole, transverse spin
L_SHADE = {24: "#8C95A3", 36: "#7B8594", 48: "#6A7485", 72: "#515C6F", 96: "#394458", 144: INK, 192: "#000000"}
L_MARK = {24: "v", 36: "<", 48: "o", 72: "s", 96: "^", 144: "D", 192: "P"}
TWO_OVER_PI = 0.6366197723675814


def letter(ax, s, dx=-0.16, dy=1.03):
    ax.text(dx, dy, f"({s})", transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="left")
