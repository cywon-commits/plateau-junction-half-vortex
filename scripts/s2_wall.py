"""Which Z3 wall is cheaper: shared canted sublattice keeps its transverse direction, or reverses it (through the pole)?"""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))  # run from data/

from s2_triangular import *
b = 0.05; L = 60; tri = Tri(L)
dom = tri.domains("wall")
def canon(h):
    E, S = three_sublattice(h, b, tries=30)
    o = np.argsort(S[:, 2]); S = S[o]                     # S[0] = down-most
    # rotate about z so that S[1] transverse is +x
    ph = np.arctan2(S[1, 1], S[1, 0]); c, s = np.cos(-ph), np.sin(-ph)
    R = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]]); S = S@R.T
    return S
flipu = np.diag([-1.0, -1.0, 1.0])
for name, h in [("Y", 1.9), ("V", 3.5)]:
    S0 = canon(h)       # rows: down, canted1, canted2
    print(name, "3-sublattice state:\n", np.round(S0, 3))
    for opt in ("keep", "flip"):
        S = np.zeros((L, L, 3))
        # domain 0 (x<0): A=down, B=c1, C=c2
        left = {0: S0[0], 1: S0[1], 2: S0[2]}
        # domain 1 (x>0): B=down; shared canted sublattice is C
        if name == "Y":
            right = {1: S0[0], 2: S0[2], 0: S0[1]} if opt == "keep" else {1: S0[0], 2: S0[1], 0: S0[2]}
        else:
            right = {1: S0[0], 2: S0[2], 0: S0[1]} if opt == "keep" else {1: S0[0]@flipu, 2: S0[2]@flipu, 0: S0[1]@flipu}
        for a in range(3):
            S[(tri.sub == a) & (dom == 0)] = left[a]; S[(tri.sub == a) & (dom == 1)] = right[a]
        S += 0.02*np.random.default_rng(0).normal(size=S.shape); S /= np.linalg.norm(S, axis=-1, keepdims=True)
        sz = np.where(tri.sub == dom, -1.0, 1.0); hpin = np.where(tri.rim, 2.0*sz, 0.0)
        S = tri.relax(S, h, b, hpin, steps=60000, dt=0.08)
        F = tri.field(S, h, b, hpin); F -= np.einsum("...i,...i", F, S)[..., None]*S
        E = (tri.energy_density(S, h, b)*tri.inside).sum()
        core = tri.inside & ~tri.rim & (tri.rho < 12)
        cl = S[core & (tri.sub == 2) & (tri.x < -6)][:, :2].mean(0); cr = S[core & (tri.sub == 2) & (tri.x > 6)][:, :2].mean(0)
        print(f"{name} {opt}: E={E:.4f} max torque {np.abs(F[tri.inside]).max():.1e}  shared sublattice C transverse: left {np.round(cl,3)} right {np.round(cr,3)}  cos={cl@cr/np.linalg.norm(cl)/np.linalg.norm(cr):+.3f}", flush=True)
