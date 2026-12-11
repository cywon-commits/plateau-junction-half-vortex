"""Task A of requests/mc-followup-for-claude-code.md: where do the two transitions V -> Pi -> P merge
(multicritical point, r = 1/4)? Plus task C: finite-size extrapolation of rho_s/T_c at h = 4, 5, 6.

For each field h:
  T_P    Potts xi/L crossing (pairs 48-96 and 72-144; quoted value = mean, error = half spread).
  T_BKT  (a) Weber-Minnhagen: at each T fit rho_s(L)/T = (2/pi)[1 + 1/(2 ln L + C)] with one free C;
             T_BKT = minimum of chi^2/dof versus T (parabola through the lowest three points).
         (b) T_L where rho_s(L)/T = 2/pi for each L, extrapolated as T_L = T_BKT + a/(ln L)^2.
  Pi window test for T between T_BKT and T_P: Potts xi/L must grow with L and rho_s/T must fall.
Usage: python scripts/mc_multicritical.py   (reads data/, writes figures/fig_mc_multicritical.png)
"""
import os, sys
import numpy as np
from scipy.optimize import least_squares
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..")
sys.path.insert(0, HERE)
from mc_analysis import load, table, jack, obs

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

TWO_PI = 2/np.pi
D = lambda f: os.path.join(ROOT, "data", f)


def crossing(tab, h, Ts, L1, L2, k=4):
    """Same rule as scripts/mc_summary.py: first sign change of S(L2) - S(L1), linear interpolation."""
    a = np.array([tab[(h, T, L1)][0][k] for T in Ts]); b = np.array([tab[(h, T, L2)][0][k] for T in Ts])
    d = b - a; i = np.where(d[:-1]*d[1:] < 0)[0]
    if len(i) == 0: return np.nan
    i = i[0]; return Ts[i] - d[i]*(Ts[i + 1] - Ts[i])/(d[i + 1] - d[i])


def rhoT(tab, h, T, L):
    v, e = tab[(h, T, L)]; return v[5]/T, e[5]/T


def wm_chi2(tab, h, T, Ls, amp=TWO_PI):
    y = np.array([rhoT(tab, h, T, L) for L in Ls]); lnL = np.log(Ls)
    res = lambda p: (amp*(1 + 1/(2*lnL + p[0])) - y[:, 0])/y[:, 1]
    best = None
    for c0 in (-5.0, 0.0, 5.0, 20.0):
        try:
            s = least_squares(res, [c0], bounds=([-2*lnL.min() + 1e-3], [1e3]))
        except ValueError:
            continue
        if best is None or s.cost < best.cost: best = s
    return 2*best.cost/(len(Ls) - 1), best.x[0]


def tbkt_wm(tab, h, Ts, Ls):
    chi = np.array([wm_chi2(tab, h, T, Ls)[0] for T in Ts])
    i = int(np.clip(np.argmin(chi), 1, len(Ts) - 2))
    p = np.polyfit(Ts[i - 1:i + 2], np.log(chi[i - 1:i + 2]), 2)
    Tm = -p[1]/(2*p[0]) if p[0] > 0 else Ts[np.argmin(chi)]
    if not (Ts[0] <= Tm <= Ts[-1]): Tm = Ts[np.argmin(chi)]
    return Tm, chi, np.argmin(chi) in (0, len(Ts) - 1)


def tbkt_extrap(tab, h, Ts, Ls):
    TL = []
    for L in Ls:
        y = np.array([rhoT(tab, h, T, L)[0] for T in Ts]) - TWO_PI
        i = np.where(y[:-1]*y[1:] < 0)[0]
        TL.append(Ts[i[0]] - y[i[0]]*(Ts[i[0] + 1] - Ts[i[0]])/(y[i[0] + 1] - y[i[0]]) if len(i) else np.nan)
    TL = np.array(TL); ok = np.isfinite(TL)
    if ok.sum() < 3: return np.nan, TL
    x = 1/np.log(np.array(Ls)[ok])**2
    return np.polyfit(x, TL[ok], 1)[1], TL


def eta_fit(tab, h, T, k, Ls):
    x = np.log(Ls); y = np.array([np.log(tab[(h, T, L)][0][k]) for L in Ls])
    w = np.array([tab[(h, T, L)][0][k]/tab[(h, T, L)][1][k] for L in Ls])**2
    A = np.vstack([x, np.ones_like(x)]).T*np.sqrt(w)[:, None]
    sol = np.linalg.lstsq(A, y*np.sqrt(w), rcond=None)[0]
    return 2 - sol[0], np.sqrt(np.linalg.inv(A.T @ A)[0, 0])


def task_a():
    tab = table(load([D("mc_multicritical.dat")]))
    hs = sorted({k[0] for k in tab}); Ls = sorted({k[2] for k in tab})
    rows = []
    print("Task A: multicritical point.  Ls =", Ls)
    print("  h  | T_P(48,96) T_P(72,144) | T_BKT WM  (chi2/dof min) | T_BKT T_L-extrap | T_P - T_BKT(WM) | rho_s(144)/T_P | eta_P  eta_Q  1/eP+1/eQ at T_P")
    for h in hs:
        Ts = np.array(sorted({k[1] for k in tab if k[0] == h}))
        t1, t2 = crossing(tab, h, Ts, 48, 96), crossing(tab, h, Ts, 72, 144)
        TP = np.nanmean([t1, t2]); dTP = max(abs(t1 - t2)/2, 0.2*(Ts[1] - Ts[0]))
        Tw, chi, edge = tbkt_wm(tab, h, Ts, Ls)
        Te, TL = tbkt_extrap(tab, h, Ts, Ls)
        r144 = np.array([rhoT(tab, h, T, 144) for T in Ts])
        rho_TP = np.interp(TP, Ts, r144[:, 0]); rho_err = np.hypot(np.interp(TP, Ts, r144[:, 1]),
                 abs(np.interp(TP + dTP, Ts, r144[:, 0]) - np.interp(TP - dTP, Ts, r144[:, 0]))/2)
        eP = np.array([eta_fit(tab, h, T, 1, Ls) for T in Ts]); eQ = np.array([eta_fit(tab, h, T, 2, Ls) for T in Ts])
        ePc, eQc = np.interp(TP, Ts, eP[:, 0]), np.interp(TP, Ts, eQ[:, 0])
        # Pi-window diagnostics at each T: slope of xi/L and rho_s/T between L = 72 and 144
        dxi = np.array([tab[(h, T, 144)][0][4] - tab[(h, T, 72)][0][4] for T in Ts])
        dxe = np.array([np.hypot(tab[(h, T, 144)][1][4], tab[(h, T, 72)][1][4]) for T in Ts])
        drho = np.array([rhoT(tab, h, T, 144)[0] - rhoT(tab, h, T, 72)[0] for T in Ts])
        rows.append(dict(h=h, Ts=Ts, TP=TP, dTP=dTP, t1=t1, t2=t2, Tw=Tw, chi=chi, edge=edge, Te=Te, TL=TL,
                         rho=rho_TP, rho_err=rho_err, eP=ePc, eQ=eQc, dxi=dxi, dxe=dxe, drho=drho))
        print(f" {h:3.1f} | {t1:.4f}     {t2:.4f}     | {Tw:.4f} ({chi.min():5.2f}{' edge' if edge else ''})  | {Te:.4f}           |"
              f" {TP - Tw:+.4f}         | {rho_TP:.3f}({rho_err:.3f})   | {ePc:.3f} {eQc:.3f} {1/ePc + 1/eQc:.2f}")
    print("\n  Pi-window diagnostics (T, d(xi/L) 72->144 with error, d(rho_s/T) 72->144, WM chi2/dof):")
    for r in rows:
        print(f"  h = {r['h']}:  T_L(rho_s/T = 2/pi) per L = " + " ".join(f"{x:.4f}" for x in r["TL"]))
        for T, a, ae, b, c in zip(r["Ts"], r["dxi"], r["dxe"], r["drho"], r["chi"]):
            mark = " <- between T_BKT and T_P" if min(r["Tw"], r["TP"]) < T < max(r["Tw"], r["TP"]) else ""
            print(f"     T = {T:.5f}  d(xi/L) = {a:+.3f}({ae:.3f})  d(rho/T) = {b:+.3f}  chi2 = {c:7.2f}{mark}")
    return tab, rows


def task_c(tab_a):
    """rho_s(L)/T_c at T_c (from data/mc_v_side_summary.npy), fit R(L) = R_inf [1 + 1/(2 ln L + C)]."""
    summ = np.load(D("mc_v_side_summary.npy"))
    fine = table(load([D("mc_fine.dat")]))
    extra = table(load([D("mc_stiffness.dat")])) if os.path.exists(D("mc_stiffness.dat")) else {}
    out = []
    print("\nTask C: rho_s(L)/T_c extrapolation (fit L = 36..144)")
    print("  h  | T_c   | rho_s/T_c per L (36 48 72 96 144)      | R_inf (WM form) | R_inf (linear in 1/ln L) | 2/(pi eta_Q)")
    for row in summ:
        h, Tc, eQ, eQe = row[0], row[1], row[5], row[6]
        if h not in (4.0, 5.0, 6.0): continue
        Ls, R, Re = [], [], []
        for L in (36, 48, 72, 96, 144):
            src = tab_a if (h == 4.0) else (extra if L == 144 else fine)
            Ts = np.array(sorted({k[1] for k in src if k[0] == h and k[2] == L}))
            if len(Ts) < 2 or not (Ts[0] <= Tc <= Ts[-1]): continue
            v = np.array([rhoT(src, h, T, L) for T in Ts])
            Ls.append(L); R.append(np.interp(Tc, Ts, v[:, 0])); Re.append(np.interp(Tc, Ts, v[:, 1]))
        Ls, R, Re = map(np.array, (Ls, R, Re)); lnL = np.log(Ls)
        f = lambda p: (p[0]*(1 + 1/(2*lnL + p[1])) - R)/Re
        s = least_squares(f, [R[-1], 5.0], bounds=([0, -2*lnL.min() + 1e-3], [10, 1e3]))
        J = s.jac; cov = np.linalg.inv(J.T @ J)*max(2*s.cost/(len(Ls) - 2), 1)
        lin = np.polyfit(1/lnL, R, 1, w=1/Re, cov=True)
        pred = 2/(np.pi*eQ); pred_e = pred*eQe/eQ
        out.append(dict(h=h, Tc=Tc, Ls=Ls, R=R, Re=Re, Rinf=s.x[0], dRinf=np.sqrt(cov[0, 0]),
                        Rlin=lin[0][1], dRlin=np.sqrt(lin[1][1, 1]), pred=pred, pred_e=pred_e))
        print(f" {h:3.1f} | {Tc:.4f} | " + " ".join(f"{x:.3f}" for x in R) +
              f" | {s.x[0]:.3f}({np.sqrt(cov[0, 0]):.3f}) | {lin[0][1]:.3f}({np.sqrt(lin[1][1, 1]):.3f})          | {pred:.3f}({pred_e:.3f})")
    return out


def figure(tab, rows, cres):
    INK, TEAL, ORANGE, GREY = "#14213D", "#1F6F78", "#B04A12", "#8A8F98"
    Ls = sorted({k[2] for k in tab}); shade = dict(zip(Ls, ["#B8BFCA", "#8E98A8", "#647086", "#3E4A5E", INK]))
    n = len(rows)
    fig, ax = plt.subplots(3, n, figsize=(3.9*n, 10.5))
    for j, r in enumerate(rows):
        h, Ts = r["h"], r["Ts"]
        a = ax[0, j]
        for L in Ls:
            v = np.array([rhoT(tab, h, T, L) for T in Ts])
            a.errorbar(Ts, v[:, 0], v[:, 1], fmt="o-", ms=3, color=shade[L], label=f"L={L}")
        a.axhline(TWO_PI, color=TEAL, ls="--", lw=1); a.text(Ts[0], TWO_PI + 0.02, "2/π", color=TEAL, fontsize=8)
        a.axvline(r["TP"], color=ORANGE, lw=1); a.axvline(r["Tw"], color=TEAL, lw=1, ls=":")
        a.set_title(f"h = {h:g}: ρ_s/T", fontsize=10); a.set_xlabel("T")
        if j == 0: a.legend(fontsize=7, frameon=False)
        b = ax[1, j]
        for L in Ls:
            v = np.array([tab[(h, T, L)][0][4] for T in Ts]); e = np.array([tab[(h, T, L)][1][4] for T in Ts])
            b.errorbar(Ts, v, e, fmt="o-", ms=3, color=shade[L])
        b.axvline(r["TP"], color=ORANGE, lw=1, label=f"T_P = {r['TP']:.4f}")
        b.axvline(r["Tw"], color=TEAL, lw=1, ls=":", label=f"T_BKT (WM) = {r['Tw']:.4f}")
        b.set_title(f"h = {h:g}: Potts ξ/L", fontsize=10); b.set_xlabel("T"); b.legend(fontsize=7, frameon=False)
    # bottom row: summaries
    H = np.array([r["h"] for r in rows])
    c = ax[2, 0]
    c.errorbar(H, [r["TP"] for r in rows], [r["dTP"] for r in rows], fmt="o-", color=ORANGE, label="T_P (Potts ξ/L crossing)")
    c.plot(H, [r["Tw"] for r in rows], "s--", color=TEAL, label="T_BKT (Weber–Minnhagen)")
    c.plot(H, [r["Te"] for r in rows], "^:", color=INK, label="T_BKT (T_L extrapolation)")
    c.set_xlabel("h"); c.set_ylabel("T"); c.set_title("Transition temperatures", fontsize=10); c.legend(fontsize=7, frameon=False)
    d = ax[2, 1]
    d.errorbar(H, [r["rho"] for r in rows], [r["rho_err"] for r in rows], fmt="o-", color=INK, label="ρ_s(L=144)/T_P")
    d.axhline(TWO_PI, color=TEAL, ls="--", lw=1, label="2/π")
    d.set_xlabel("h"); d.set_title("ρ_s/T_P", fontsize=10); d.legend(fontsize=7, frameon=False)
    e = ax[2, 2]
    e.plot(H, [r["TP"] - r["Tw"] for r in rows], "o-", color=ORANGE, label="T_P − T_BKT (WM)")
    e.plot(H, [r["TP"] - r["Te"] for r in rows], "^:", color=INK, label="T_P − T_BKT (T_L extrap.)")
    e.axhline(0, color=GREY, lw=1); e.set_xlabel("h"); e.set_title("Width of the Π window", fontsize=10)
    e.legend(fontsize=7, frameon=False)
    f = ax[2, 3] if n > 3 else None
    if f is not None and cres:
        for k, cr in enumerate(cres):
            col = [TEAL, ORANGE, INK][k % 3]
            f.errorbar(1/np.log(cr["Ls"]), cr["R"], cr["Re"], fmt="o", color=col, label=f"h = {cr['h']:g}")
            f.errorbar([0], [cr["pred"]], [cr["pred_e"]], fmt="x", color=col, ms=9)
            f.errorbar([0.005*(k + 1)], [cr["Rinf"]], [cr["dRinf"]], fmt="D", mfc="none", color=col, ms=6)
        f.set_xlabel("1 / ln L"); f.set_title("Task C: ρ_s(L)/T_c → L=∞ (◇ fit, × 2/(πη_Q))", fontsize=9)
        f.axhline(TWO_PI, color=GREY, ls=":", lw=1); f.legend(fontsize=7, frameon=False); f.set_xlim(-0.01, 0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(ROOT, "figures", "fig_mc_multicritical.png"), dpi=140)


if __name__ == "__main__":
    tab, rows = task_a()
    cres = task_c(tab)
    figure(tab, rows, cres)
