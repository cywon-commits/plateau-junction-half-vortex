"""Fig. 6: the plateau-like phase above the V phase ends near h* = 3.7 (data/mc_multicritical.dat), and the resulting
temperature-field diagram (with the Y-side control and the single transitions at h = 5, 6).
Run from the repository root:  python figures/fig6_window.py"""
import os, sys, io, contextlib
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..")
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(ROOT, "scripts"))
from style import *
import matplotlib.pyplot as plt
import mc_multicritical as mm
OUT = os.path.join(ROOT, "manuscript", "figures", "fig6_window.pdf")
SINGLE = [(5.0, 0.212), (6.0, 0.160)]            # single transitions, notes/v-side-phase-diagram.md Sec. 7
YSIDE = (2.0, 0.367, 0.140)                      # h, T_Potts, T(rho_s/T = 2/pi, L = 96), Sec. 7.5


def data():
    with contextlib.redirect_stdout(io.StringIO()):
        tab, rows = mm.task_a()
    Ls = [48, 72, 96, 144]; out = []
    for r in rows:
        rho = {L: (np.interp(r["TP"], r["Ts"], [mm.rhoT(tab, r["h"], T, L)[0] for T in r["Ts"]]),
                   np.interp(r["TP"], r["Ts"], [mm.rhoT(tab, r["h"], T, L)[1] for T in r["Ts"]])) for L in Ls}
        out.append(dict(h=r["h"], TP=r["TP"], dTP=r["dTP"], Tw=r["Tw"], TL144=r["TL"][-1], rho=rho))
    return out


def make(rows=None):
    rows = data() if rows is None else rows; H = np.array([r["h"] for r in rows])
    fig = plt.figure(figsize=(COLW, 4.3)); gs = fig.add_gridspec(2, 1, hspace=0.62, left=0.16, right=0.96, top=0.96, bottom=0.1)
    a = fig.add_subplot(gs[0])
    for L in (48, 72, 96, 144):
        a.errorbar(H, [r["rho"][L][0] for r in rows], [r["rho"][L][1] for r in rows], color=L_SHADE[L], marker=L_MARK[L], ms=3.5, lw=0.9, elinewidth=0.7, label=f"$L={L}$")
    a.axhline(TWO_OVER_PI, color=GREY, lw=0.7, ls="--"); a.text(3.27, TWO_OVER_PI + 0.03, r"$2/\pi$", fontsize=8)
    a.set_xlim(3.2, 4.1); a.set_ylim(0, 1.3); a.set_xticks([3.3, 3.5, 3.7, 4.0])
    a.set_xlabel(r"$h/J$"); a.set_ylabel(r"$\rho_s(L)/T_P$"); a.legend(loc="upper left", handlelength=1.2, labelspacing=0.25, borderaxespad=0.2); letter(a, "a", dx=-0.17)
    b = fig.add_subplot(gs[1])
    hP = [YSIDE[0]] + list(H); TP = [YSIDE[1]] + [r["TP"] for r in rows]
    win = [r for r in rows if r["TP"] - r["Tw"] > 2*r["dTP"]]
    b.plot(hP, TP, color=C_P, marker="s", ms=3.8, lw=0, label=r"Potts order sets in, $T_P$")
    b.plot([YSIDE[0]] + [r["h"] for r in win], [YSIDE[2]] + [r["Tw"] for r in win], color=C_T, marker="o", mfc="white", ms=3.8, lw=0, label="transverse order sets in")
    b.plot([s[0] for s in SINGLE], [s[1] for s in SINGLE], color=C_V, marker="D", ms=3.8, lw=0, label="single transition")
    b.axvspan(3.5, 3.8, color="#E9E2D0", lw=0, zorder=0); b.text(3.65, 0.03, r"$h^*$", ha="center", fontsize=8.5)
    b.axvline(3.0, color=GREY, lw=0.5, ls=":")
    b.text(2.0, 0.25, "plateau", fontsize=8, ha="center"); b.text(2.0, 0.06, "Y", fontsize=9, color=C_Y, ha="center"); b.text(5.2, 0.08, "V", fontsize=9, color=C_V, ha="center")
    b.text(4.9, 0.36, "paramagnet", fontsize=8, ha="center")
    b.set_xlim(1.5, 6.5); b.set_ylim(0, 0.45); b.set_xticks([2, 3, 4, 5, 6]); b.set_yticks([0, 0.1, 0.2, 0.3, 0.4])
    b.set_xlabel(r"$h/J$"); b.set_ylabel(r"$T/J$"); b.legend(loc="lower left", bbox_to_anchor=(0.0, 1.0), ncols=2, handlelength=1.0, labelspacing=0.2, columnspacing=1.0, borderaxespad=0.1, fontsize=7.5); letter(b, "b", dx=-0.17, dy=1.16)
    return fig


if __name__ == "__main__":
    make().savefig(OUT)
