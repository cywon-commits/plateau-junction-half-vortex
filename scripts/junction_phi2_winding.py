"""Winding of the transverse quadrupole Phi_2 = sum_i (S_i^+)^2 around the relaxed three-wall junctions (data/s2.pkl),
and the non-coplanarity of the junction core.

Phi_2 is taken per up triangle and averaged over discs of radius 2.5 along circles of radius R.
The scalar chirality is taken after interpolating each sublattice linearly to the triangle centre,
which removes the part that comes only from the gradient of the spin-plane angle.
Run from the repository root:  python scripts/junction_phi2_winding.py
"""
import os, sys, pickle
import numpy as np
from scipy.spatial import cKDTree
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, os.path.join(ROOT, "src"))
from s2_triangular import Tri

res = pickle.load(open(os.path.join(ROOT, "data", "s2.pkl"), "rb"))
tri = Tri(96)


def phi2_winding(S, radii=(8, 14, 20, 26, 32)):
    kap, xc, yc, ok, down, St = tri.plane_axis(S)
    phi2 = ((St[..., 0] + 1j*St[..., 1])**2).sum(-1)
    tree = cKDTree(np.stack([xc[ok], yc[ok]], -1)); p2 = phi2[ok]; out = []
    for rad in radii:
        ang = np.linspace(0, 2*np.pi, 1440, endpoint=False)
        idx = tree.query_ball_point(np.stack([rad*np.cos(ang), rad*np.sin(ang)], -1), r=2.5)
        z = np.array([p2[i].mean() for i in idx])
        out.append((rad, round(float(np.angle(np.roll(z, -1)/z).sum()/(2*np.pi)), 3), round(float(np.abs(z).min()/np.abs(z).max()), 3)))
    return out


def chi_interp(S, rc=2.2, rmax=34):
    ins = tri.inside; X = np.stack([tri.x[ins], tri.y[ins]], -1); Sv = S[ins]; sub = tri.sub[ins]
    kap, xc, yc, ok, down, St = tri.plane_axis(S); r = np.hypot(xc, yc)
    sel = ok & (r < rmax); P = np.stack([xc[sel], yc[sel]], -1); vec = []
    for a in range(3):
        Xa, Sa = X[sub == a], Sv[sub == a]; nb = cKDTree(Xa).query_ball_point(P, rc); out = np.zeros((len(P), 3))
        for k, ii in enumerate(nb):
            A = np.c_[np.ones(len(ii)), Xa[ii] - P[k]]; out[k] = np.linalg.lstsq(A, Sa[ii], rcond=None)[0][0]
        vec.append(out/np.linalg.norm(out, axis=1, keepdims=True))
    return np.abs(np.einsum("ki,ki->k", vec[0], np.cross(vec[1], vec[2]))), np.hypot(*P.T)


if __name__ == "__main__":
    edges = [0, 2, 4, 6, 8, 12, 16, 24, 34]
    for (name, seed), (S, h, E) in sorted(res.items()):
        print(f"{name:8s} h={h} seed {seed}: Phi2 winding (R, turns, min/max |Phi2| on the loop) {phi2_winding(S)}")
        c, r = chi_interp(S)
        print("     interpolated |chi| max in shells:", "  ".join(f"{a}-{b}: {c[(r >= a) & (r < b)].max():.1e}" for a, b in zip(edges[:-1], edges[1:])),
              "| triangles with |chi| > 0.05:", int((c > 0.05).sum()), "within r <", round(float(r[c > 0.05].max()), 1))
