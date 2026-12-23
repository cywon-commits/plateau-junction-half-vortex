"""Fig. 3: curvature flux through one chirality hemisphere of X(M)/U(1) versus M (scripts/euler_flux.py).
Run from the repository root:  python figures/fig3_flux.py"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..")
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(ROOT, "scripts"))
from style import *
import matplotlib.pyplot as plt
from euler_flux import flux
OUT = os.path.join(ROOT, "manuscript", "figures", "fig3_flux.pdf")
MS = [0.2, 0.4, 0.6, 0.8, 0.9, 1.1, 1.2, 1.5, 1.8, 2.1, 2.5, 2.8]


def data():
    rows = []
    for M in MS:
        a, b, c = (flux(M, n)/np.pi for n in (750, 1500, 3000))
        rows.append((M, c, c - (c - b)**2/((c - b) - (b - a))))        # raw at n = 3000 and Aitken extrapolation
    return np.array(rows)


def make(rows=None):
    rows = data() if rows is None else rows
    fig, ax = plt.subplots(figsize=(COLW, 2.1)); fig.subplots_adjust(left=0.16, right=0.97, bottom=0.2, top=0.95)
    ax.plot([0, 1], [-2, -2], color=C_Y, lw=1.2); ax.plot([1, 3], [1, 1], color=C_V, lw=1.2)
    ax.axvline(1, color=GREY, lw=0.5, ls=":")
    lo, hi = rows[:, 0] < 1, rows[:, 0] > 1
    ax.plot(rows[lo, 0], rows[lo, 2], "o", mfc="white", mec=C_Y, mew=1.0, ms=4.5, zorder=5)
    ax.plot(rows[hi, 0], rows[hi, 2], "s", mfc="white", mec=C_V, mew=1.0, ms=4.5, zorder=5)
    ax.text(0.5, -1.72, r"$e=-2$, $\mathbb{RP}^3$", color=C_Y, ha="center", fontsize=8)
    ax.text(2.0, 0.55, r"$e=+1$, $S^3$", color=C_V, ha="center", fontsize=8)
    ax.set_xlim(0, 3); ax.set_ylim(-2.5, 1.5); ax.set_yticks([-2, -1, 0, 1]); ax.set_xticks([0, 0.5, 1, 1.5, 2, 2.5, 3])
    ax.set_xlabel(r"$M=h/3J$"); ax.set_ylabel(r"hemisphere flux $/\,\pi$")
    return fig


if __name__ == "__main__":
    make().savefig(OUT)
