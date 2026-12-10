"""Twist between the three walls of the Y junction versus distance, and the one-parameter wall-channel model
Delta'' = Delta/(l r)  (walls = stiff 1D phase channels, sectors = linear interpolation),  l = 2 pi K_w/(9 rho)."""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import numpy as np, pickle
from scipy.spatial import cKDTree
from scipy.integrate import solve_bvp
from scipy.optimize import minimize_scalar
from s2_triangular import Tri

def twist_profile(name, radii=(10, 14, 18, 22, 26, 30, 34), L=96):
    tri = Tri(L); S, _ = pickle.load(open(name, "rb"))
    kap, xc, yc, ok, down, St = tri.plane_axis(S)
    ii = np.indices(down.shape); g = lambda k: St[ii[0], ii[1], (down+k) % 3]
    T = g(1) - g(2); psi = (T[..., 0] + 1j*T[..., 1])[ok]; tree = cKDTree(np.stack([xc[ok], yc[ok]], -1))
    def ph(R, az):
        a = np.radians(az); return psi[tree.query_ball_point([R*np.cos(a), R*np.sin(a)], r=2.5)].mean()
    out = []
    for R in radii:
        w = [0.5*(ph(R, az-12) + ph(R, az+12)) for az in (30, 150, 270)]          # phase at the three walls
        d = np.abs(np.degrees([np.angle(w[1]/w[0]), np.angle(w[2]/w[1]), np.angle(w[0]/w[2])]))
        out.append(np.sort(d)[:2].mean())                                       # the two equal twists (third = -2 Delta)
    return np.array(radii, float), np.array(out)

def model(l, r, D, Rrim=38.5):
    f = lambda x, y: np.vstack([y[1], y[0]/(l*x)])
    bc = lambda ya, yb: np.array([ya[0]-D[0], yb[1]])                           # fixed at the first point, free at the rim
    x = np.linspace(r[0], Rrim, 60)
    return solve_bvp(f, bc, x, np.vstack([D[0]-0.5*(x-r[0]), 0*x-0.5])).sol

def fit(r, D, Rrim=38.5):
    o = minimize_scalar(lambda l: ((model(l, r, D, Rrim)(r)[0]-D)**2).sum(), bounds=(5, 2000), method="bounded")
    return o.x, np.sqrt(o.fun/len(r))

if __name__ == "__main__":
    for name in sys.argv[1:] or ["s2_Yuni.pkl", "s2_Y2.pkl"]:
        r, D = twist_profile(name); l, rms = fit(r, D)
        print(f"{name}: twist Delta(r) = {np.round(D, 1).tolist()} deg at r = {r.astype(int).tolist()};  fit l = {l:.1f}, rms deviation {rms:.2f} deg")
