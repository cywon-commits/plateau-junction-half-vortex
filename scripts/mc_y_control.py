"""Y-side control at h = 2 (data/mc_y_control.dat, L = 48, 72, 96): the Potts and the BKT transitions are separate.
Prints xi_P/L, rho_s/T and the exponents from the slope of ln S against ln L, the crossing of xi_P/L (Potts),
and the temperature where rho_s/T = 2/pi (BKT) with the exponents there.
Run from the repository root:  python scripts/mc_y_control.py
"""
import os, sys
import numpy as np
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mc_analysis as ma

F = os.path.join(ROOT, "data", "mc_y_control.dat"); h = 2.0; LS = (48, 72, 96)
tab = ma.table(ma.load([F])); Ts = sorted({k[1] for k in tab})
tau = {(float(f[3]), int(f[1])): float(f[6]) for f in (l.split() for l in open(F) if l.startswith("#tau"))}


def eta3(T, k):
    v = np.array([tab[(h, T, L)][0][k] for L in LS]); e = np.array([tab[(h, T, L)][1][k] for L in LS])
    w = (v/e)**2; A = np.c_[np.ones(3), np.log(LS)]; cov = np.linalg.inv(A.T @ (A*w[:, None])); beta = cov @ A.T @ (w*np.log(v))
    return 2 - beta[1], np.sqrt(cov[1, 1])


rows = {}
print("T | xiP/L (48,72,96) | rho_s/T (48,72,96) | eta_P | eta_Q | eta_perp | tau_int(|mP|^2), L=96")
for T in Ts:
    xs = [tab[(h, T, L)][0][4] for L in LS]; rs = [tab[(h, T, L)][0][5]/T for L in LS]; er = [tab[(h, T, L)][1][5]/T for L in LS]
    rows[T] = (xs, rs, eta3(T, 1), eta3(T, 2), eta3(T, 0))
    print(f"{T:.3f} | " + " ".join(f"{a:.3f}" for a in xs) + " | " + " ".join(f"{a:.3f}({1e3*b:.0f})" for a, b in zip(rs, er))
          + " | " + " | ".join(f"{x:.3f}({dx:.3f})" for x, dx in rows[T][2:]) + f" | {tau.get((T, 96), float('nan')):.0f}")
TP = [T for T in Ts if T > 0.3]; TB = [T for T in Ts if T < 0.2]


def cross(L1, L2):
    d = np.array([tab[(h, T, L2)][0][4] - tab[(h, T, L1)][0][4] for T in TP]); i = np.where(np.sign(d[:-1]) != np.sign(d[1:]))[0]
    return [TP[k] - d[k]*(TP[k+1] - TP[k])/(d[k+1] - d[k]) for k in i]


c = cross(48, 72) + cross(72, 96); Tc = np.mean(c)
print(f"\nPotts: xi_P/L crossings {np.round(c, 4)}, mean {Tc:.4f}")
for nm, k in (("eta_P", 2), ("eta_Q", 3), ("eta_perp", 4)):
    print(f"  {nm} = {np.interp(Tc, TP, [rows[T][k][0] for T in TP]):.3f}({np.interp(Tc, TP, [rows[T][k][1] for T in TP]):.3f})")
for j, L in enumerate(LS):
    print(f"BKT: rho_s/T = 2/pi at T = {np.interp(-2/np.pi, -np.array([rows[T][1][j] for T in TB]), TB):.4f} (L = {L})")
Tb = np.interp(-2/np.pi, -np.array([rows[T][1][2] for T in TB]), TB)
for nm, k in (("eta_P", 2), ("eta_Q", 3), ("eta_perp", 4)):
    print(f"  {nm} = {np.interp(Tb, TB, [rows[T][k][0] for T in TB]):.3f}({np.interp(Tb, TB, [rows[T][k][1] for T in TB]):.3f})")
