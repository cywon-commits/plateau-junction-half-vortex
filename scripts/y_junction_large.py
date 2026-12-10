"""Y junction in a larger system: does the wall twist Delta(r) decay beyond l ~ 37?  (L-BFGS from the uniform-phase state)"""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import numpy as np, pickle
from scipy.optimize import minimize
from s2_triangular import Tri, three_sublattice

L = int(sys.argv[1]) if len(sys.argv) > 1 else 192; b = 0.05; h = 1.9; tri = Tri(L)
dom = tri.domains("junction"); sz = np.where(tri.sub == dom, -1.0, 1.0); hpin = np.where(tri.rim, 2.0*sz, 0.0)
E0, S0 = three_sublattice(h, b, tries=30); S0 = S0[np.argsort(S0[:, 2])]
ph = np.arctan2(S0[1, 1], S0[1, 0]); c, s = np.cos(-ph), np.sin(-ph); S0 = S0 @ np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]]).T
S = np.zeros((L, L, 3))
for d in range(3):
    for k in range(3): S[(dom == d) & (tri.sub == (d+k) % 3)] = S0[k]
S += 0.02*np.random.default_rng(0).normal(size=S.shape); S /= np.linalg.norm(S, axis=-1, keepdims=True)
idx = np.nonzero(tri.inside); Rm = np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0]])        # polar axis along y: no spin sits near it
def unpack(x):
    th, p = x[:len(idx[0])], x[len(idx[0]):]
    T = S.copy(); T[idx] = np.stack([np.sin(th)*np.cos(p), np.sin(th)*np.sin(p), np.cos(th)], -1) @ Rm
    return T, th, p
def fun(x):
    T, th, p = unpack(x)
    E = (tri.energy_density(T, h, b)*tri.inside).sum() - (hpin*T[..., 2]*tri.inside).sum()
    F = tri.field(T, h, b, hpin)[idx] @ Rm.T
    dth = np.stack([np.cos(th)*np.cos(p), np.cos(th)*np.sin(p), -np.sin(th)], -1); dph = np.stack([-np.sin(th)*np.sin(p), np.sin(th)*np.cos(p), 0*th], -1)
    return E, -np.concatenate([(F*dth).sum(-1), (F*dph).sum(-1)])
Sr = S[idx] @ Rm.T; x = np.concatenate([np.arccos(np.clip(Sr[:, 2], -1, 1)), np.arctan2(Sr[:, 1], Sr[:, 0])])
for rnd in range(8):
    res = minimize(fun, x, jac=True, method="L-BFGS-B", options=dict(maxiter=5000, maxfun=7000, gtol=1e-9, ftol=1e-15, maxcor=30)); x = res.x
    print(f"round {rnd}: E={res.fun:.5f} |grad|max={np.abs(res.jac).max():.1e} iters={res.nit}", flush=True)
    pickle.dump((unpack(x)[0], h), open(f"s2_Yuni_L{L}.pkl", "wb"))
    if np.abs(res.jac).max() < 1e-7: break
