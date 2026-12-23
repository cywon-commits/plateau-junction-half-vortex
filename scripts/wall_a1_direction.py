"""Z3 domain wall that is uniform along a1 (wall normal perpendicular to a bond), second direction besides
the a1 + a2 wall of wall_stability.py.

Rows m = 0..M-1, three columns c = n mod 3 (period 3 along a1); sublattice = (c - m) mod 3.
Bonds: (m,c)-(m,c+1), (m,c)-(m+1,c), (m,c)-(m+1,c-1).
Left end: domain A. Right end: domain A translated by `shift` and rotated by alpha about z.
Start from non-coplanar noise, relax, report E(alpha) per unit length and the scalar chirality of each row.
Run from the repository root:  python scripts/wall_a1_direction.py
"""
import os, sys
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import wall_stability as ws
J, b = 1.0, 0.05


def strip(h, m0, shift, alpha, M=120, noise=0.3, seed=0):
    rg = np.random.default_rng(seed); mm, cc = np.meshgrid(np.arange(M), np.arange(3), indexing="ij")
    A = m0[(cc - mm) % 3]; B = (m0 @ ws.Rz(alpha).T)[(cc - mm + shift) % 3]
    S0 = np.where((mm < M//2)[..., None], A, B); fixed = (mm < 6) | (mm >= M - 6)
    x0 = np.where(fixed[..., None], S0, ws.unit(S0 + noise*rg.normal(size=S0.shape)))

    def f(x):
        V = x.reshape(M, 3, 3); n = np.linalg.norm(V, axis=-1, keepdims=True); S = np.where(fixed[..., None], S0, V/n)
        g = np.zeros_like(S); E = 0.0
        d = (S*np.roll(S, -1, 1)).sum(-1); E += (J*d - b*d*d).sum(); c = (J - 2*b*d)[..., None]
        g += c*np.roll(S, -1, 1) + np.roll(c*S, 1, 1)
        P, Q = S[:-1], S[1:]
        d = (P*Q).sum(-1); E += (J*d - b*d*d).sum(); c = (J - 2*b*d)[..., None]; g[:-1] += c*Q; g[1:] += c*P
        Q = np.roll(S[1:], 1, 1)                                  # Q[m,c] = S[m+1,c-1]
        d = (P*Q).sum(-1); E += (J*d - b*d*d).sum(); c = (J - 2*b*d)[..., None]; g[:-1] += c*Q; g[1:] += np.roll(c*P, -1, 1)
        E -= h*S[..., 2].sum(); g[..., 2] -= h
        g = (g - (g*S).sum(-1, keepdims=True)*S)/n; g[fixed] = 0
        return E, g.ravel()
    r = minimize(f, x0.ravel(), jac=True, method="L-BFGS-B", options=dict(maxiter=100000, maxfun=200000, ftol=1e-15, gtol=1e-9))
    S = np.where(fixed[..., None], S0, ws.unit(r.x.reshape(M, 3, 3)))
    chi = np.abs(np.einsum("mi,mi->m", S[:, 0], np.cross(S[:, 1], S[:, 2])))
    return r.fun, chi.max(), np.abs(r.jac).max()


if __name__ == "__main__":
    for h in (1.9, 3.5):
        m0, e0, c0 = ws.cell_ground(h, tries=60); M = 120
        Eref = strip(h, m0, 0, 0.0, M=M, noise=0.0)[0]          # same open ends, no wall
        for shift in (1, 2):
            print(f"h={h} shift {shift}: alpha(deg) | wall energy per unit length | max|chi| | max|grad|")
            for a_deg in range(0, 181, 30):
                best = min((strip(h, m0, shift, np.deg2rad(a_deg), M=M, seed=s) for s in range(4)), key=lambda t: t[0])
                print(f"     {a_deg:4d}  {(best[0] - Eref)/3:10.6f}  {best[1]:.1e}  {best[2]:.0e}")
