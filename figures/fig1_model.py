"""Fig. 1: three-sublattice states and the linkage configuration space below and above the plateau.
Run from the repository root:  python figures/fig1_model.py"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from style import *
import matplotlib.pyplot as plt
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "manuscript", "figures", "fig1_model.pdf")


def curve(ax, M, lo, **kw):
    t = np.linspace(lo, lo + 2*np.pi, 801); A, B = np.meshgrid(t, t, indexing="ij")
    g = (np.sin(A) + np.sin(B))**2 + (M - np.cos(A) - np.cos(B))**2 - 1
    return ax.contour(A/np.pi, B/np.pi, g, levels=[0], **kw)


def make():
    fig = plt.figure(figsize=(TEXTW, 2.55))
    gs = fig.add_gridspec(1, 5, width_ratios=[0.8, 0.8, 0.8, 1.5, 1.5], wspace=0.5, left=0.02, right=0.99, bottom=0.17, top=0.88)
    # (a) the three states
    M1, M2 = 0.6, 1.8
    t0 = np.arccos((1 + M1)/2); a = np.arccos((M2**2 + 3)/(4*M2)); b = np.arctan2(2*np.sin(a), M2 - 2*np.cos(a))
    states = [("Y", [np.pi, t0, -t0], C_Y), ("up-up-down", [np.pi, 0.0, 0.0], GREY), ("V", [b, -a, -a], C_V)]
    for k, (name, th, col) in enumerate(states):
        ax = fig.add_subplot(gs[0, k]); ax.set_aspect("equal"); ax.axis("off")
        off = [0, -0.16, 0.16] if name == "up-up-down" else [0, -0.07, 0.07] if name == "V" else [0, 0, 0]
        for t, o in zip(th, off):
            ax.annotate("", xy=(np.sin(t) + o, np.cos(t)), xytext=(o, 0), arrowprops=dict(arrowstyle="-|>", color=col, lw=1.5, mutation_scale=10))
        lab = {"Y": [("A", 0, -1.25), ("B", 0.78, 0.92), ("C", -0.78, 0.92)], "up-up-down": [("A", 0, -1.25), ("B, C", 0, 1.22)],
               "V": [("A", 1.2*np.sin(th[0]), 1.2*np.cos(th[0])), ("B, C", 1.3*np.sin(th[1]) - 0.1, 1.3*np.cos(th[1]))]}[name]
        for d, x, y in lab: ax.text(x, y, d, ha="center", va="center", fontsize=8, color=INK)
        ax.set_xlim(-1.4, 1.4); ax.set_ylim(-1.6, 2.2)
        ax.text(0, 2.15, name, ha="center", va="top", fontsize=9, color=INK)
        if k == 0:
            ax.annotate("", xy=(-1.25, 0.6), xytext=(-1.25, -0.6), arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.9, mutation_scale=8))
            ax.text(-1.25, -0.82, r"$h$", ha="center", va="top", fontsize=9)
            letter(ax, "a", dx=0.0, dy=1.0)
    # (b) M < 1: two circles exchanged by the mirror
    ax = fig.add_subplot(gs[0, 3]); ax.set_aspect("equal")
    curve(ax, M1, 0.0, colors=[C_Y], linewidths=1.2)
    for s, mk in ((1, "o"), (-1, "o")):
        pts = [(np.pi, s*t0 % (2*np.pi)), (-s*t0 % (2*np.pi), np.pi), (s*t0 % (2*np.pi), -s*t0 % (2*np.pi))]
        for (x, y), d in zip(pts, "ABC"):
            ax.plot(x/np.pi, y/np.pi, mk, ms=4.5, mfc=C_Y if s > 0 else "white", mec=C_Y, mew=1.0, zorder=5)
    p, q = (np.pi, t0), (np.pi, 2*np.pi - t0)
    ax.plot([p[0]/np.pi, q[0]/np.pi], [p[1]/np.pi, q[1]/np.pi], ls=":", color=INK, lw=0.9, zorder=2)
    ax.text(0.84, 0.27, r"$p$", fontsize=9); ax.text(1.07, 1.62, r"$R_\pi p$", fontsize=9)
    ax.plot(1, 1, "+", color=INK, ms=6, mew=0.8)
    ax.set_xlim(0, 2); ax.set_ylim(0, 2); ax.set_xticks([0, 0.5, 1, 1.5, 2]); ax.set_yticks([0, 0.5, 1, 1.5, 2])
    ax.set_xlabel(r"$\theta_A/\pi$"); ax.set_ylabel(r"$\theta_B/\pi$", labelpad=1)
    ax.set_title(r"$M=0.6$", loc="left"); letter(ax, "b", dx=-0.3)
    # (c) M > 1: one circle, mirror image half a turn away
    ax = fig.add_subplot(gs[0, 4]); ax.set_aspect("equal")
    curve(ax, M2, -np.pi, colors=[C_V], linewidths=1.2)
    six = {"A+": (b, -a), "B-": (a, -b), "C+": (-a, -a), "A-": (-b, a), "B+": (-a, b), "C-": (a, a)}
    for name, (x, y) in six.items():
        ax.plot(x/np.pi, y/np.pi, "o", ms=4.5, mfc=C_V if name[1] == "+" else "white", mec=C_V, mew=1.0, zorder=5)
        f = {"A+": (1.17, 1.55), "A-": (1.17, 1.55)}.get(name, (0.66, 0.66))
        ax.text(f[0]*x/np.pi, f[1]*y/np.pi, name[0] + ("$+$" if name[1] == "+" else "$-$"), ha="center", va="center", fontsize=8)
    ax.plot([b/np.pi, -b/np.pi], [-a/np.pi, a/np.pi], ls=":", color=INK, lw=0.9, zorder=2)
    ax.plot(0, 0, "+", color=INK, ms=6, mew=0.8)
    ax.set_xlim(-0.68, 0.68); ax.set_ylim(-0.68, 0.68); ax.set_xticks([-0.5, 0, 0.5]); ax.set_yticks([-0.5, 0, 0.5])
    ax.set_xlabel(r"$\theta_A/\pi$"); ax.set_ylabel(r"$\theta_B/\pi$", labelpad=1)
    ax.set_title(r"$M=1.8$", loc="left"); letter(ax, "c", dx=-0.3)
    return fig


if __name__ == "__main__":
    make().savefig(OUT)
