"""Is the phase texture around the Y junction a converged minimum?  Re-minimise stored junction states with L-BFGS
(gradient flow is very slow for long-wavelength phase modes) and print the Z3-covariant phase arg(psi_Y) on loops."""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import numpy as np, pickle
from scipy.optimize import minimize
from scipy.spatial import cKDTree
from s2_triangular import Tri

b = 0.05; L = 96; tri = Tri(L); h = 1.9
dom = tri.domains("junction"); sz = np.where(tri.sub == dom, -1.0, 1.0); hpin = np.where(tri.rim, 2.0*sz, 0.0)
idx = np.nonzero(tri.inside)

def unpack(x, S0):
    th, ph = x[:len(idx[0])], x[len(idx[0]):]
    S = S0.copy(); S[idx] = np.stack([np.sin(th)*np.cos(ph), np.sin(th)*np.sin(ph), np.cos(th)], -1)
    return S, th, ph

def fun(x, S0):
    S, th, ph = unpack(x, S0)
    E = (tri.energy_density(S, h, b)*tri.inside).sum() - (hpin*S[..., 2]*tri.inside).sum()
    F = tri.field(S, h, b, hpin)[idx]                                  # F = -dE/dS
    dth = np.stack([np.cos(th)*np.cos(ph), np.cos(th)*np.sin(ph), -np.sin(th)], -1)
    dph = np.stack([-np.sin(th)*np.sin(ph), np.sin(th)*np.cos(ph), 0*th], -1)
    return E, -np.concatenate([(F*dth).sum(-1), (F*dph).sum(-1)])

def profile(S):
    kap, xc, yc, ok, down, St = tri.plane_axis(S)
    ii = np.indices(down.shape); g = lambda k: St[ii[0], ii[1], (down+k) % 3]
    T = g(1) - g(2); psi = (T[..., 0] + 1j*T[..., 1])[ok]
    tree = cKDTree(np.stack([xc[ok], yc[ok]], -1)); out = {}
    for R in (8, 16, 28):
        a = np.radians(np.arange(0, 360, 15)); q = tree.query_ball_point(np.stack([R*np.cos(a), R*np.sin(a)], -1), r=2.0)
        z = np.array([psi[i].mean() for i in q]); ph = np.unwrap(np.angle(z))
        out[R] = (np.degrees(ph.max()-ph.min()), np.degrees(np.angle(z[np.r_[1:len(z), 0]]/z).sum())/360)
    return out

if __name__ == "__main__":
    for name in sys.argv[1:]:
        S0, _ = pickle.load(open(name, "rb"))
        x = np.concatenate([np.arccos(np.clip(S0[idx][:, 2], -1, 1)), np.arctan2(S0[idx][:, 1], S0[idx][:, 0])])
        E0, g0 = fun(x, S0)
        print(f"{name}: start  E={E0:.5f} |grad|max={np.abs(g0).max():.1e}  phase span on loops R=8,16,28 (deg) and winding: { {k: (round(v[0]), round(v[1], 2)) for k, v in profile(S0).items()} }", flush=True)
        for rnd in range(4):
            res = minimize(fun, x, args=(S0,), jac=True, method="L-BFGS-B", options=dict(maxiter=4000, maxfun=6000, gtol=1e-9, ftol=1e-15, maxcor=30))
            x = res.x; S, _, _ = unpack(x, S0)
            print(f"   round {rnd}: E={res.fun:.5f} |grad|max={np.abs(res.jac).max():.1e} iters={res.nit}  span/winding: { {k: (round(v[0]), round(v[1], 2)) for k, v in profile(S).items()} }", flush=True)
        pickle.dump((S, h), open(name.replace(".pkl", "_lbfgs.pkl"), "wb"))
