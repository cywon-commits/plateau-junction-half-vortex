"""S2: triangular Heisenberg AF + biquadratic (stabilises the collinear UUD 1/3 plateau at T=0) in a field.
H = J sum S_i.S_j - b sum (S_i.S_j)^2 - h sum S_i^z
Three Z3 domains (down sublattice = A,B,C) meeting at a junction; rim pinned only in S^z -> transverse phase is free.
Measure the winding of the spin-plane axis around the junction in plateau / Y / V phases.
"""
import numpy as np, matplotlib, sys
matplotlib.use("Agg")
import matplotlib.pyplot as plt

J = 1.0

def three_sublattice(h, b, tries=40, seed=0):
    from scipy.optimize import minimize
    rg = np.random.default_rng(seed)
    def E(p):
        th, ph = p[:3], p[3:]
        S = np.stack([np.sin(th)*np.cos(ph), np.sin(th)*np.sin(ph), np.cos(th)], -1)
        d = [S[0]@S[1], S[1]@S[2], S[2]@S[0]]
        return J*sum(d) - b*sum(x*x for x in d) - h/3*S[:, 2].sum()
    best = None
    for _ in range(tries):
        r = minimize(E, rg.uniform(0, np.pi, 6), method="BFGS")
        if best is None or r.fun < best.fun: best = r
    th, ph = best.x[:3], best.x[3:]
    S = np.stack([np.sin(th)*np.cos(ph), np.sin(th)*np.sin(ph), np.cos(th)], -1)
    return best.fun, S

class Tri:
    def __init__(self, L):
        self.L = L
        i, j = np.meshgrid(np.arange(L), np.arange(L), indexing="ij")
        self.i, self.j = i, j
        self.x = i + 0.5*j; self.y = np.sqrt(3)/2*j
        self.sub = (i - j) % 3
        cx, cy = self.x.mean(), self.y.mean()
        self.x -= cx; self.y -= cy
        self.rho = np.hypot(self.x, self.y); self.phi = np.arctan2(self.y, self.x)
        self.Rd = np.sqrt(3)/4*(L-1) - 1.0
        self.inside = self.rho <= self.Rd
        self.rim = self.inside & (self.rho > self.Rd - 2.0)
        self.shifts = [(1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1)]

    def nb(self, S):
        for di, dj in self.shifts:
            yield np.roll(S, (-di, -dj), axis=(0, 1)), (np.roll(self.inside, (-di, -dj), axis=(0, 1)) & self.inside)

    def field(self, S, h, b, hpin=None):
        F = np.zeros_like(S)
        for Sn, v in self.nb(S):
            d = np.einsum("...i,...i", S, Sn)[..., None]
            F += v[..., None]*(-J*Sn + 2*b*d*Sn)
        F[..., 2] += h
        if hpin is not None: F[..., 2] += hpin
        return F

    def energy_density(self, S, h, b):
        e = np.zeros(S.shape[:2])
        for Sn, v in self.nb(S):
            d = np.einsum("...i,...i", S, Sn)
            e += 0.5*v*(J*d - b*d*d)
        return e - h*S[..., 2]

    def relax(self, S, h, b, hpin=None, steps=20000, dt=0.05):
        for t in range(steps):
            F = self.field(S, h, b, hpin)
            F -= np.einsum("...i,...i", F, S)[..., None]*S
            S = S + dt*F*self.inside[..., None]
            S /= np.linalg.norm(S, axis=-1, keepdims=True)
        return S

    def domains(self, kind="junction"):
        """index of the 'down' sublattice in each region"""
        if kind == "junction":
            return (np.floor(((self.phi + np.pi/2) % (2*np.pi))/(2*np.pi/3)).astype(int)) % 3
        if kind == "single":
            return np.zeros_like(self.sub)
        if kind == "wall":
            return (self.x > 0).astype(int)

    def plane_axis(self, S):
        """vector chirality kappa on up-triangles (i,j),(i+1,j),(i,j+1); its horizontal part is the normal of the spin plane"""
        S1 = S; S2 = np.roll(S, (-1, 0), axis=(0, 1)); S3 = np.roll(S, (0, -1), axis=(0, 1))
        ok = self.inside & np.roll(self.inside, (-1, 0), axis=(0, 1)) & np.roll(self.inside, (0, -1), axis=(0, 1))
        # order the three sites by sublattice index so that kappa has a fixed handedness
        subs = np.stack([self.sub, np.roll(self.sub, (-1, 0), axis=(0, 1)), np.roll(self.sub, (0, -1), axis=(0, 1))], -1)
        St = np.stack([S1, S2, S3], -2)
        order = np.argsort(subs, axis=-1)
        St = np.take_along_axis(St, order[..., None], axis=-2)
        A, B, C = St[..., 0, :], St[..., 1, :], St[..., 2, :]
        kap = np.cross(A, B) + np.cross(B, C) + np.cross(C, A)
        xc = (self.x + np.roll(self.x, (-1, 0), axis=(0, 1)) + np.roll(self.x, (0, -1), axis=(0, 1)))/3
        yc = (self.y + np.roll(self.y, (-1, 0), axis=(0, 1)) + np.roll(self.y, (0, -1), axis=(0, 1)))/3
        down = np.argmin(St[..., 2], axis=-1)
        return kap, xc, yc, ok, down, St

def axis_winding(tri, kap, xc, yc, ok, radius, npts=720):
    """winding number of the headless axis of kappa_perp along a circle (in units of 2pi; half-integers allowed)"""
    from scipy.interpolate import NearestNDInterpolator
    # doubled-angle field is single valued for an axis
    c2 = kap[..., 0]**2 - kap[..., 1]**2; s2 = 2*kap[..., 0]*kap[..., 1]
    pts = np.stack([xc[ok], yc[ok]], -1)
    # smooth over a few cells to remove sublattice-scale noise
    from scipy.spatial import cKDTree
    tree = cKDTree(pts)
    ang = np.linspace(0, 2*np.pi, npts, endpoint=False)
    q = np.stack([radius*np.cos(ang), radius*np.sin(ang)], -1)
    idx = tree.query_ball_point(q, r=2.5)
    C = np.array([c2[ok][ii].mean() for ii in idx]); Sg = np.array([s2[ok][ii].mean() for ii in idx])
    a2 = np.arctan2(Sg, C)
    d = np.diff(np.concatenate([a2, a2[:1]])); d = (d + np.pi) % (2*np.pi) - np.pi
    return d.sum()/(2*np.pi)/2, np.hypot(C, Sg), a2/2

if __name__ == "__main__":
    b = 0.1
    hs = np.linspace(1.5, 4.5, 31)
    print("3-sublattice ground states (b=%.2f):" % b)
    for h in hs:
        E, S = three_sublattice(h, b)
        Sz = np.sort(S[:, 2]); perp = np.linalg.norm(S[:, :2], axis=1).max()
        print(f"h={h:.2f} E={E:.4f} m={S[:,2].mean():.4f} Sz={np.round(Sz,3)} max|S_perp|={perp:.3f}")
