"""Z3 domain wall of the triangular-lattice model H = J sum S.S - b sum (S.S)^2 - h sum Sz,
wall uniform along a1 + a2, so spins depend on k = n - m only (sublattice = k mod 3):
  E = sum_k J[2 S_k.S_{k+1} + S_k.S_{k+2}] - b[2 (S_k.S_{k+1})^2 + (S_k.S_{k+2})^2] - h Sz_k.
Left end: domain A. Right end: domain A translated by `shift` sites and rotated by alpha about z.
Start from a NON-coplanar random perturbation, relax, and report E(alpha), max scalar chirality."""
import numpy as np, sys
from scipy.optimize import minimize
J, b = 1.0, 0.05
rng = np.random.default_rng(3)

def unit(v): return v/np.linalg.norm(v, axis=-1, keepdims=True)

def cell_ground(h, tries=200):
    def e(x):
        S = unit(x.reshape(3, 3)); d = [S[0]@S[1], S[1]@S[2], S[2]@S[0]]
        return 3*J*sum(d) - 3*b*sum(q*q for q in d) - h*S[:, 2].sum()
    best = min((minimize(e, rng.normal(size=9), method='BFGS', options={'gtol': 1e-12}) for _ in range(tries)), key=lambda r: r.fun)
    S = unit(best.x.reshape(3, 3))
    # rotate about z so that the state lies in the xz-plane if coplanar
    chi = S[0] @ np.cross(S[1], S[2])
    i = np.argmax(np.hypot(S[:, 0], S[:, 1]))
    ph = np.arctan2(S[i, 1], S[i, 0]); c, s = np.cos(-ph), np.sin(-ph)
    R = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
    return S @ R.T, best.fun/3, chi

def Rz(a):
    c, s = np.cos(a), np.sin(a); return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])

def energy_grad(x, L, fixed, S0):
    V = x.reshape(L, 3); n = np.linalg.norm(V, axis=1, keepdims=True); S = V/n
    S = np.where(fixed[:, None], S0, S)
    E = 0.0; g = np.zeros_like(S)
    for off, w in ((1, 2.0), (2, 1.0)):
        d = (S[:-off]*S[off:]).sum(1)
        E += (w*(J*d - b*d*d)).sum()
        c = (w*(J - 2*b*d))[:, None]
        g[:-off] += c*S[off:]; g[off:] += c*S[:-off]
    E -= 0  # Zeeman below
    return E, g, S, n

def relax(h, m, shift, alpha, L=240, noise=0.3, seed=0, coplanar=False):
    r = np.random.default_rng(seed)
    k = np.arange(L)
    A = m[k % 3]; B = (m @ Rz(alpha).T)[(k + shift) % 3]
    S0 = np.where((k < L//2)[:, None], A, B)
    fixed = (k < 9) | (k >= L - 9)
    pert = r.normal(size=(L, 3))*noise
    if coplanar: pert[:, 1] = 0
    x0 = np.where(fixed[:, None], S0, unit(S0 + pert)).ravel()
    def f(x):
        E, g, S, n = energy_grad(x, L, fixed, S0)
        E -= h*S[:, 2].sum(); g[:, 2] -= h
        g = (g - (g*S).sum(1, keepdims=True)*S)/n
        g[fixed] = 0
        return E, g.ravel()
    res = minimize(f, x0, jac=True, method='L-BFGS-B', options={'maxiter': 200000, 'maxfun': 400000, 'ftol': 1e-15, 'gtol': 1e-10})
    S = unit(res.x.reshape(L, 3)); S = np.where(fixed[:, None], S0, S)
    chi = np.einsum('ki,ki->k', S[:-2], np.cross(S[1:-1], S[2:]))
    return res.fun, np.abs(chi).max(), S

if __name__ == "__main__":
    for h in (1.9, 3.5):
        m, e0, chi0 = cell_ground(h)
        L = 240
        print(f"\nh = {h}: 3-sublattice ground state (rows = sublattices), energy/site {e0:.6f}, chirality {chi0:.1e}")
        print(np.round(m, 4))
        for shift in (1, 2):
            alphas = np.deg2rad(np.arange(0, 181, 30))
            rows = []
            for a in alphas:
                best = min((relax(h, m, shift, a, L=L, seed=s) for s in range(4)), key=lambda t: t[0])
                Ecop = min(relax(h, m, shift, a, L=L, seed=s, coplanar=True)[0] for s in range(2))
                rows.append((np.rad2deg(a), best[0] - L*e0, best[1], Ecop - L*e0))
            print(f" shift {shift}:  alpha  E_wall(noncoplanar start)  max|chi|   E_wall(coplanar start)")
            for r_ in rows: print(f"          {r_[0]:5.0f}  {r_[1]:12.6f}        {r_[2]:9.2e}  {r_[3]:12.6f}")
