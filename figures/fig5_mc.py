"""Fig. 5: Monte Carlo at the single transition above the plateau (h = 5) and the Y-side control (h = 2).
Run from the repository root:  python figures/fig5_mc.py"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..")
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(ROOT, "scripts"))
from style import *
import matplotlib.pyplot as plt
import mc_analysis as ma
OUT = os.path.join(ROOT, "manuscript", "figures", "fig5_mc.pdf")
TC5 = 0.212


def eta_fit(tab, h, T, k, Ls):
    v = np.array([tab[(h, T, L)][0][k] for L in Ls]); e = np.array([tab[(h, T, L)][1][k] for L in Ls])
    w = (v/e)**2; A = np.c_[np.ones(len(Ls)), np.log(Ls)]; cov = np.linalg.inv(A.T @ (A*w[:, None])); beta = cov @ A.T @ (w*np.log(v))
    return 2 - beta[1], np.sqrt(cov[1, 1])


def make():
    t5 = ma.table(ma.load([os.path.join(ROOT, "data", "mc_fine.dat")])); t2 = ma.table(ma.load([os.path.join(ROOT, "data", "mc_y_control.dat")]))
    T5 = sorted({k[1] for k in t5 if k[0] == 5.0}); L5 = [36, 48, 72, 96]
    T2 = sorted({k[1] for k in t2 if k[1] < 0.2}); L2 = [48, 72, 96]
    fig, ax = plt.subplots(1, 4, figsize=(TEXTW, 2.25)); fig.subplots_adjust(left=0.065, right=0.99, bottom=0.2, top=0.86, wspace=0.42)
    for L in L5:
        kw = dict(color=L_SHADE[L], marker=L_MARK[L], ms=3.2, lw=0.9, capsize=0, elinewidth=0.7, label=f"$L={L}$")
        ax[0].errorbar(T5, [t5[(5.0, T, L)][0][4] for T in T5], [t5[(5.0, T, L)][1][4] for T in T5], **kw)
        ax[1].errorbar(T5, [t5[(5.0, T, L)][0][5]/T for T in T5], [t5[(5.0, T, L)][1][5]/T for T in T5], **kw)
    for k, col, mk, lab in ((1, C_P, "s", r"$\eta_P$"), (2, C_Q, "^", r"$\eta_Q$"), (0, C_T, "o", r"$\eta_\perp$")):
        e = np.array([eta_fit(t5, 5.0, T, k, L5) for T in T5]); ax[2].errorbar(T5, e[:, 0], e[:, 1], color=col, marker=mk, ms=3.2, lw=0.9, elinewidth=0.7, label=lab)
    eP = np.array([eta_fit(t5, 5.0, T, 1, L5)[0] for T in T5]); eQ = np.array([eta_fit(t5, 5.0, T, 2, L5)[0] for T in T5])
    ax[2].plot(T5, (eP + eQ)/4, color=GREY, lw=0, marker="D", ms=5.5, mfc="none", mew=0.9, label=r"$(\eta_P+\eta_Q)/4$", zorder=1)
    for L in L2:
        ax[3].errorbar(T2, [t2[(2.0, T, L)][0][5]/T for T in T2], [t2[(2.0, T, L)][1][5]/T for T in T2],
                       color=L_SHADE[L], marker=L_MARK[L], ms=3.2, lw=0.9, elinewidth=0.7, label=f"$L={L}$")
    for a in (ax[1], ax[3]):
        a.axhline(TWO_OVER_PI, color=GREY, lw=0.7, ls="--")
    ax[1].text(0.1895, TWO_OVER_PI - 0.2, r"$2/\pi$", fontsize=8, ha="left"); ax[3].text(0.1195, TWO_OVER_PI - 0.11, r"$2/\pi$", fontsize=8, ha="left")
    for a in ax[:2]: a.axvline(TC5, color=C_V, lw=0.7, ls=":")
    ax[2].plot([TC5, TC5], [0, 1.1], color=C_V, lw=0.7, ls=":")
    ax[0].text(TC5 + 0.001, 0.97, r"$T_c$", color=C_V, fontsize=8, transform=ax[0].get_xaxis_transform(), va="top")
    ax[0].set_ylabel(r"$\xi_P/L$"); ax[1].set_ylabel(r"$\rho_s/T$"); ax[2].set_ylabel("exponent"); ax[3].set_ylabel(r"$\rho_s/T$")
    ax[1].set_ylim(0, 2.6); ax[2].set_ylim(0, 1.9); ax[3].set_ylim(0, 1.2)
    for a, s, ttl in zip(ax, "abcd", (r"$h=5J$", r"$h=5J$", r"$h=5J$", r"$h=2J$")):
        a.set_xlabel(r"$T/J$"); letter(a, s, dx=-0.3); a.set_title(ttl, loc="right", color=C_V if s != "d" else C_Y)
        a.margins(x=0.05)
    ax[1].legend(loc="upper right", handlelength=1.2, borderaxespad=0.0, labelspacing=0.2, ncols=2, columnspacing=0.8)
    ax[2].legend(loc="upper left", handlelength=1.2, borderaxespad=0.0, labelspacing=0.2, ncols=2, columnspacing=0.8)
    ax[3].legend(loc="upper right", handlelength=1.2, borderaxespad=0.2, labelspacing=0.25)
    return fig


if __name__ == "__main__":
    make().savefig(OUT)
