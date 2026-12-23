"""Fig. 2: winding of the transverse quadrupole around relaxed three-wall junctions (data/junction_configurations.npz).
Run from the repository root:  python figures/fig2_junction.py"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..")
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(ROOT, "src"))
from style import *
import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
from s2_triangular import Tri
OUT = os.path.join(ROOT, "manuscript", "figures", "fig2_junction.pdf"); RAD = 20


def phi2(tri, S):
    kap, xc, yc, ok, down, St = tri.plane_axis(S)
    return ((St[..., 0] + 1j*St[..., 1])**2).sum(-1)[ok], xc[ok], yc[ok]


def on_circle(z, x, y, rad, n=720):
    ang = np.linspace(0, 2*np.pi, n, endpoint=False); tree = cKDTree(np.c_[x, y])
    idx = tree.query_ball_point(np.c_[rad*np.cos(ang), rad*np.sin(ang)], r=2.5)
    return ang, np.array([z[i].mean() for i in idx])


def make():
    tri = Tri(96)
    fig = plt.figure(figsize=(COLW, 3.55))
    gs = fig.add_gridspec(2, 3, width_ratios=[1, 1, 0.06], height_ratios=[1, 0.62], hspace=0.42, wspace=0.12, left=0.13, right=0.9, top=0.93, bottom=0.12)
    prof = {}
    conf = np.load(os.path.join(ROOT, "data", "junction_configurations.npz"))
    for k, (name, key, col) in enumerate((("Y", "Y_h1.9", C_Y), ("V", "V_h3.5", C_V))):
        S, h = conf["spins_" + key], float(conf["field_" + key])
        z, x, y = phi2(tri, S); ax = fig.add_subplot(gs[0, k]); ax.set_aspect("equal")
        sc = ax.scatter(x, y, c=np.angle(z), s=1.6, cmap="twilight", vmin=-np.pi, vmax=np.pi, lw=0, rasterized=True)
        for a in (-90, 30, 150):
            ax.plot([0, 39*np.cos(np.radians(a))], [0, 39*np.sin(np.radians(a))], color="white", lw=0.8, ls=(0, (3, 2)))
        t = np.linspace(0, 2*np.pi, 200); ax.plot(RAD*np.cos(t), RAD*np.sin(t), color=INK, lw=0.7)
        ax.set_xlim(-41, 41); ax.set_ylim(-41, 41); ax.set_xticks([-40, 0, 40] if k == 0 else [0, 40]); ax.set_yticks([-40, 0, 40] if k == 0 else [])
        ax.set_xlabel(r"$x$ (lattice spacings)"); ax.set_title(f"{name} phase, $h={h:g}J$", loc="left", color=INK)
        if k == 0: ax.set_ylabel(r"$y$", labelpad=0); letter(ax, "a", dx=-0.38)
        ang, zc = on_circle(z, x, y, RAD); prof[name] = (ang, np.unwrap(np.angle(zc)), col)
    cax = fig.add_subplot(gs[0, 2]); cb = fig.colorbar(sc, cax=cax, ticks=[-np.pi, 0, np.pi]); cb.ax.set_yticklabels([r"$-\pi$", "0", r"$\pi$"])
    cb.set_label(r"$\arg\Phi_2$", labelpad=-4)
    ax = fig.add_subplot(gs[1, :2])
    for name, (ang, u, col) in prof.items():
        ax.plot(ang/(2*np.pi), (u - u[0])/(2*np.pi), color=col, lw=1.3, ls="-" if name == "V" else "--")
        ax.text(1.015, (u[-1] - u[0])/(2*np.pi), name, color=col, va="center", fontsize=9)
    for a in (30/360, 150/360, 270/360): ax.axvline(a, color=GREY, lw=0.5, ls=":")
    ax.set_xlim(0, 1); ax.set_ylim(-1.15, 1.15); ax.set_yticks([-1, -0.5, 0, 0.5, 1]); ax.set_xticks([0, 0.25, 0.5, 0.75, 1])
    ax.set_xlabel(r"polar angle on the circle $/\,2\pi$"); ax.set_ylabel(r"$\Delta\arg\Phi_2\,/\,2\pi$"); letter(ax, "b", dx=-0.17, dy=1.0)
    return fig


if __name__ == "__main__":
    make().savefig(OUT)
