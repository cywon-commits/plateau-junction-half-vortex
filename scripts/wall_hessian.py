"""Hessian of the relaxed coplanar wall: smallest eigenvalue overall and in the out-of-plane sector.
Scans h and b. alpha* = 0 for Y (h below plateau), pi for V (h above plateau)."""
import numpy as np
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import wall_stability as ws
from scipy.optimize import minimize

def hessian(h, S, L, fixed):
    free = np.where(~fixed)[0]
    # tangent basis: e1 in xz-plane (in-plane), e2 = y (out-of-plane) for a coplanar configuration
    e2 = np.tile(np.array([0., 1., 0.]), (L, 1)); e1 = np.cross(e2, S)
    def grad(Sx):
        g = np.zeros_like(Sx)
        for off, w in ((1, 2.0), (2, 1.0)):
            d = (Sx[:-off]*Sx[off:]).sum(1); c = (w*(ws.J - 2*ws.b*d))[:, None]
            g[:-off] += c*Sx[off:]; g[off:] += c*Sx[:-off]
        g[:, 2] -= h
        return g
    def tgrad(u):  # u: (nfree, 2) tangent displacement -> projected gradient via exponential map
        d = np.zeros((L, 3)); d[free] = u[:, :1]*e1[free] + u[:, 1:]*e2[free]
        Sx = ws.unit(S + d)
        g = grad(Sx); g = g - (g*Sx).sum(1, keepdims=True)*Sx
        return np.stack([(g[free]*e1[free]).sum(1), (g[free]*e2[free]).sum(1)], 1).ravel()
    n = 2*len(free); H = np.empty((n, n)); eps = 1e-5
    for j in range(n):
        u = np.zeros(n); u[j] = eps
        H[:, j] = (tgrad(u.reshape(-1, 2)) - tgrad(-u.reshape(-1, 2)))/(2*eps)
    H = (H + H.T)/2
    ev_all = np.linalg.eigvalsh(H)
    ev_out = np.linalg.eigvalsh(H[1::2, 1::2])
    ev_in = np.linalg.eigvalsh(H[0::2, 0::2])
    mixed = np.abs(H[0::2, 1::2]).max()
    return ev_all[0], ev_in[0], ev_out[0], mixed

if __name__ == "__main__":
    print("   b     h   phase alpha*   max|chi|   min eig (all)  min eig (in-plane)  min eig (out-of-plane)  in/out coupling")
    for b in (0.02, 0.05, 0.10):
        ws.b = b
        lo, hi = 3 - 18*b, 3 + 6*b
        for h in (0.5*lo, 0.8*lo, lo - 0.1, hi + 0.1, hi + 1.0, 6.0, 8.0):
            m, e0, chi0 = ws.cell_ground(h, tries=60)
            phase = 'Y' if h < lo else 'V'
            a = 0.0 if phase == 'Y' else np.pi
            L = 180
            E, chi, S = min((ws.relax(h, m, 1, a, L=L, seed=s) for s in range(3)), key=lambda t: t[0])
            # make exactly coplanar for the basis (it is to 1e-6): zero the y-component
            S[:, 1] = 0; S = ws.unit(S)
            fixed = (np.arange(L) < 9) | (np.arange(L) >= L - 9)
            ea, ei, eo, mx = hessian(h, S, L, fixed)
            print(f"{b:5.2f} {h:5.2f}   {phase}   {np.rad2deg(a):5.0f}   {chi:9.1e}   {ea:11.5f}   {ei:14.5f}   {eo:16.5f}   {mx:14.1e}")
