"""Fig. 4: Coulomb-gas phases in the plane of the two couplings and the bare stiffness ratio versus field.
Run from the repository root:  python figures/fig4_sequence.py"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..")
sys.path.insert(0, HERE)
from style import *
import matplotlib.pyplot as plt
OUT = os.path.join(ROOT, "manuscript", "figures", "fig4_sequence.pdf")
pi = np.pi


def make():
    h, M, l, rc, rs, ra, r = np.load(os.path.join(ROOT, "data", "v_side_bare_stiffness.npy")).T
    fig = plt.figure(figsize=(COLW, 4.75))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.45, 1], hspace=0.42, left=0.16, right=0.96, top=0.96, bottom=0.09)
    a = fig.add_subplot(gs[0])
    B, A = np.meshgrid(np.linspace(0, 4, 801), np.linspace(0, 2.6, 521))
    ph = np.zeros(B.shape, int)
    ph[(A > 2/pi) & (A + B > 8/pi) & (B > 9/(2*pi))] = 1                      # V
    ph[(A < 2/pi) & (B > 8/pi)] = 2                                           # plateau-like
    ph[(B < 9/(2*pi)) & (A + B > 8/pi) & (A > 2/pi) & (B > 2/pi)] = 3         # floating
    a.contourf(B, A, ph, levels=np.arange(-0.5, 4), colors=["#FFFFFF", "#F6DCCB", "#DCE4EE", "#F4EBD3"])
    a.contour(B, A, ph, levels=np.arange(0.5, 3.5), colors=INK, linewidths=0.8)
    for txt, (x, y) in {"V": (2.55, 1.08), "plateau-like": (3.25, 0.3), "critical": (0.98, 2.42), "paramagnet": (0.3, 1.25)}.items():
        a.text(x, y, txt, ha="center", va="center", fontsize=8.5, color=INK, rotation=90 if txt == "paramagnet" else 0)
    for rr, ls, lab in [(0.15, "-", "0.15"), (0.29, "--", "0.29"), (0.55, "-.", "0.55"), (0.9, ":", "0.9")]:
        b0 = min(4, 2.6/rr); bb = np.linspace(0, b0, 50); a.plot(bb, rr*bb, color=GREY, lw=1.0, ls=ls)
        a.annotate("", xy=(0.50*b0, 0.50*b0*rr), xytext=(0.56*b0, 0.56*b0*rr), arrowprops=dict(arrowstyle="-|>", color=GREY, lw=0.8, mutation_scale=8))
        xe = 0.93*b0; a.text(xe, rr*xe + 0.1, f"$r={lab}$", fontsize=7.5, color=INK, ha="right", va="bottom", rotation=np.degrees(np.arctan(rr*4/2.6*0.69)))
    a.set_xlim(0, 4); a.set_ylim(0, 2.6); a.set_xticks([0, 1, 2, 3, 4]); a.set_yticks([0, 2/pi, 1, 2])
    a.set_yticklabels(["0", r"$2/\pi$", "1", "2"])
    a.set_xlabel(r"$\rho_\chi/T$"); a.set_ylabel(r"$\rho_s/T$"); letter(a, "a", dx=-0.17)
    b = fig.add_subplot(gs[1]); V, Y = M > 1, M < 1
    b.plot(h[V], r[V], color=C_V, lw=1.4); b.plot(h[Y], r[Y], color=C_Y, lw=1.4, ls="--")
    b.text(1.35, 0.5, "Y side", color=C_Y, fontsize=8); b.text(5.0, 0.26, "V side", color=C_V, fontsize=8)
    for thr, lab in [(0.25, "1/4"), (1/3, "1/3"), (7/9, "7/9")]:
        i = np.where((r[V][:-1] - thr)*(r[V][1:] - thr) < 0)[0][0]; hx = np.interp(thr, r[V][i:i+2], h[V][i:i+2])
        b.plot([3, hx], [thr, thr], color=GREY, lw=0.6, ls=":"); b.plot([hx, hx], [0, thr], color=GREY, lw=0.6, ls=":")
        b.text(3.08, thr + 0.02, lab, fontsize=7.5, color=INK)
    b.axvline(3, color=INK, lw=0.6)
    b.set_xlim(0, 9); b.set_ylim(0, 1); b.set_xticks(range(0, 10, 1)); b.set_yticks([0, 0.25, 0.5, 0.75, 1])
    b.set_xlabel(r"$h/J$"); b.set_ylabel(r"bare $r=\rho_s/\rho_\chi$"); letter(b, "b", dx=-0.17)
    return fig


if __name__ == "__main__":
    make().savefig(OUT)
