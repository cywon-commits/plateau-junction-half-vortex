import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))  # run from data/
from s2_triangular import *
import pickle, sys
b = 0.05
L = 96
tri = Tri(L)
def init(kind, seed, h):
    rg = np.random.default_rng(seed)
    dom = tri.domains(kind)
    sz = np.where(tri.sub == dom, -1.0, 1.0)
    S = np.zeros((L, L, 3)); S[..., 2] = sz
    S[..., :2] = 0.15*rg.normal(size=(L, L, 2))
    S /= np.linalg.norm(S, axis=-1, keepdims=True)
    hpin = np.where(tri.rim, 2.0*sz, 0.0)
    return S, hpin, dom
res = {}
for name, h in [("Y", 1.9), ("plateau", 2.7), ("V", 3.5)]:
    for seed in (0, 1, 2):
        S, hpin, dom = init("junction", seed, h)
        S = tri.relax(S, h, b, hpin, steps=60000, dt=0.05)
        # convergence: max torque
        F = tri.field(S, h, b, hpin); F -= np.einsum("...i,...i", F, S)[..., None]*S
        kap, xc, yc, ok, down, St = tri.plane_axis(S)
        ws = []
        for rad in (8, 14, 20, 26):
            w, amp, ang = axis_winding(tri, kap, xc, yc, ok, rad)
            ws.append((rad, round(float(w), 3), round(float(amp.min()), 4)))
        E = (tri.energy_density(S, h, b)*tri.inside).sum()
        print(name, "h=", h, "seed", seed, "max torque", float(np.abs(F[tri.inside]).max()).__round__(6), "E=", round(float(E), 4), "axis winding (R, w, min amp):", ws, flush=True)
        res[(name, seed)] = (S, h, E)
pickle.dump(res, open("s2.pkl", "wb"))
