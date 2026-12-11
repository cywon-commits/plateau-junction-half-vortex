"""Summary of the fine Monte Carlo scan: T_c from Potts xi/L crossings, exponents at T_c,
and the tests of the half-junction relations (notes/v-side-phase-diagram.md, section 4):
  1/eta_P + 1/eta_Q = 4,   eta_perp = (eta_P + eta_Q)/4,   rho_s/T_c = 2/(pi eta_Q),
  r = rho_s/rho_chi = eta_P/eta_Q.
eta from the slope of ln S versus ln L over L >= 36. Usage: python mc_summary.py fine.dat [outdir]
"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mc_analysis import load, table

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

data = load([sys.argv[1]]); tab = table(data)
outdir = sys.argv[2] if len(sys.argv) > 2 else "."
hs = sorted({k[0] for k in tab}); Ls = sorted({k[2] for k in tab})
FIT = [L for L in Ls if L >= 36]


def eta_fit(h, T, k):
    x = np.log(FIT); y = np.array([np.log(tab[(h, T, L)][0][k]) for L in FIT])
    w = np.array([tab[(h, T, L)][0][k]/tab[(h, T, L)][1][k] for L in FIT])**2
    A = np.vstack([x, np.ones_like(x)]).T*np.sqrt(w)[:, None]
    sol, res, *_ = np.linalg.lstsq(A, y*np.sqrt(w), rcond=None)
    cov = np.linalg.inv(A.T @ A)
    return 2 - sol[0], np.sqrt(cov[0, 0])


def crossing(h, Ts, L1, L2, k=4):
    a = np.array([tab[(h, T, L1)][0][k] for T in Ts]); b = np.array([tab[(h, T, L2)][0][k] for T in Ts])
    d = b - a; i = np.where(d[:-1]*d[1:] < 0)[0]
    if len(i) == 0: return np.nan
    i = i[0]; return Ts[i] - d[i]*(Ts[i + 1] - Ts[i])/(d[i + 1] - d[i])


def interp(Ts, v, Tc): return np.interp(Tc, Ts, v)


rows = []
print("  h   | Tc(36,72) Tc(48,96) | eta_P   eta_Q   eta_perp | 1/eP+1/eQ (pred 4) | (eP+eQ)/4 vs eta_perp | rho_s/Tc (L=96) vs 2/(pi eQ) | r = eP/eQ")
for h in hs:
    Ts = np.array(sorted({k[1] for k in tab if k[0] == h}))
    Tc1, Tc2 = crossing(h, Ts, 36, 72), crossing(h, Ts, 48, 96)
    Tc = np.nanmean([Tc1, Tc2])
    E = {k: np.array([eta_fit(h, T, k) for T in Ts]) for k in (0, 1, 2)}
    eP, eQ, e1 = (interp(Ts, E[k][:, 0], Tc) for k in (1, 2, 0))
    dP, dQ, d1 = (interp(Ts, E[k][:, 1], Tc) for k in (1, 2, 0))
    # temperature uncertainty of Tc: half the spread of the two crossings, at least 0.3 grid step
    dT = max(abs(Tc1 - Tc2)/2, 0.3*(Ts[1] - Ts[0]))
    slope = lambda k: (interp(Ts, E[k][:, 0], Tc + dT) - interp(Ts, E[k][:, 0], Tc - dT))/2
    eP_err = np.hypot(dP, slope(1)); eQ_err = np.hypot(dQ, slope(2)); e1_err = np.hypot(d1, slope(0))
    rho = np.array([tab[(h, T, 96)][0][5]/T for T in Ts]); rhoc = interp(Ts, rho, Tc)
    rho_err = abs(interp(Ts, rho, Tc + dT) - interp(Ts, rho, Tc - dT))/2
    G = 1/eP + 1/eQ; G_err = np.hypot(eP_err/eP**2, eQ_err/eQ**2)
    rows.append(dict(h=h, Tc=Tc, dT=dT, eP=eP, eQ=eQ, e1=e1, eP_err=eP_err, eQ_err=eQ_err, e1_err=e1_err,
                     G=G, G_err=G_err, rho=rhoc, rho_err=rho_err, Ts=Ts, rhoT=rho, E=E))
    print(f" {h:4.1f} | {Tc1:.4f}   {Tc2:.4f}   | {eP:.3f}({eP_err:.3f}) {eQ:.3f}({eQ_err:.3f}) {e1:.3f}({e1_err:.3f}) | "
          f"{G:5.2f}({G_err:.2f})        | {(eP + eQ)/4:.3f} vs {e1:.3f}        | {rhoc:.3f}({rho_err:.3f}) vs {2/(np.pi*eQ):.3f}        | {eP/eQ:.2f}")

# figure: for each field, rho_s/T and xi_P/L versus T, plus exponents at Tc
INK, TEAL, ORANGE, GREY = "#14213D", "#1F6F78", "#B04A12", "#8A8F98"
cols = {24: "#C9CED6", 36: "#9AA3B0", 48: "#6B7686", 72: "#3E4A5E", 96: INK}
fig, ax = plt.subplots(2, len(hs) + 1, figsize=(4.0*(len(hs) + 1), 7.6))
for j, rw in enumerate(rows):
    h, Ts = rw["h"], rw["Ts"]
    a = ax[0, j]
    for L in Ls:
        a.plot(Ts, [tab[(h, T, L)][0][5]/T for T in Ts], "o-", ms=3, color=cols[L], label=f"L={L}")
    a.axhline(2/np.pi, color=TEAL, ls="--", lw=1); a.axhline(4/np.pi, color=ORANGE, ls="--", lw=1)
    a.text(Ts[0], 2/np.pi + 0.03, "2/π (BKT)", color=TEAL, fontsize=8); a.text(Ts[0], 4/np.pi + 0.03, "4/π (two fields)", color=ORANGE, fontsize=8)
    a.axvline(rw["Tc"], color=GREY, lw=1)
    a.set_title(f"h = {h:g}:  ρ_s/T", fontsize=10); a.set_xlabel("T")
    if j == 0: a.legend(fontsize=7, frameon=False)
    b = ax[1, j]
    for L in Ls:
        b.plot(Ts, [tab[(h, T, L)][0][4] for T in Ts], "o-", ms=3, color=cols[L])
    b.axvline(rw["Tc"], color=GREY, lw=1)
    b.set_title(f"h = {h:g}:  Potts ξ/L  (T_c = {rw['Tc']:.3f})", fontsize=10); b.set_xlabel("T")
c = ax[0, -1]
H = [r["h"] for r in rows]
c.errorbar(H, [r["eP"] for r in rows], [r["eP_err"] for r in rows], fmt="o", color=ORANGE, label="η_P (Potts)")
c.errorbar(H, [r["eQ"] for r in rows], [r["eQ_err"] for r in rows], fmt="s", color=TEAL, label="η_Q (quadrupole)")
c.errorbar(H, [r["e1"] for r in rows], [r["e1_err"] for r in rows], fmt="^", color=INK, label="η_⊥ (K point)")
c.plot(H, [(r["eP"] + r["eQ"])/4 for r in rows], "x", color=GREY, ms=9, label="(η_P+η_Q)/4")
c.axhline(0.25, color=GREY, ls=":", lw=1); c.axhline(0.5, color=GREY, ls=":", lw=1)
c.set_title("Exponents at T_c", fontsize=10); c.set_xlabel("h"); c.legend(fontsize=7, frameon=False)
d = ax[1, -1]
d.errorbar(H, [r["G"] for r in rows], [r["G_err"] for r in rows], fmt="o", color=ORANGE, label="1/η_P + 1/η_Q")
d.axhline(4, color=ORANGE, ls="--", lw=1)
d.errorbar(H, [r["rho"] for r in rows], [r["rho_err"] for r in rows], fmt="s", color=INK, label="ρ_s/T_c (L=96)")
d.plot(H, [2/(np.pi*r["eQ"]) for r in rows], "x", color=TEAL, ms=9, label="2/(π η_Q)")
d.axhline(2/np.pi, color=TEAL, ls=":", lw=1)
d.set_ylim(0, 6); d.set_title("Half-junction relations at T_c (h = 8 off scale)", fontsize=10); d.set_xlabel("h"); d.legend(fontsize=7, frameon=False)
fig.tight_layout()
fig.savefig(os.path.join(outdir, "fig_mc_v_side.png"), dpi=140)
np.save(os.path.join(outdir, "mc_v_side_summary.npy"),
        np.array([(r["h"], r["Tc"], r["dT"], r["eP"], r["eP_err"], r["eQ"], r["eQ_err"], r["e1"], r["e1_err"], r["G"], r["G_err"], r["rho"], r["rho_err"]) for r in rows]))
