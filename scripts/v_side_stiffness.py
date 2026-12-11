"""Bare (T = 0, b -> 0) stiffnesses of the two angles of the coplanar ground manifold.

Coplanar ground states of a triangle with S_A + S_B + S_C = M z (M = h/3J) form the planar
linkage space P0(M). Each state is labelled by
  chi : position on a P0 circle, normalised so that one loop of the circle is 2 pi
        (M > 1: one circle, six V minima, a loop = 6 walls; M < 1: one of two circles,
        three Y minima, a loop = 3 walls),
  phi : rotation of the spin plane about z.
Energy density of slow variations: (rho_chi/2)(grad chi)^2 + (rho_s/2)(grad phi)^2.

Method: on an L x L triangular lattice (b = 0, so P0 is exactly degenerate) modulate
s = s0 + delta cos(k.r) (s = arclength on P0 in angle space) or phi = delta cos(k.r), along three
directions, and read the stiffness tensor from the energy cost. rho(s) is local; the flat
loop stiffness is rho_chi = (oint sqrt(det rho_ss) ds / 2 pi)^2.
Bare means: no relaxation off P0, no thermal renormalisation. Upper bounds.
"""
import numpy as np

L = 48
n, m = np.meshgrid(np.arange(L), np.arange(L), indexing="ij")
SUB = (n - m) % 3
X, Y = n + m/2, m*np.sqrt(3)/2
AREA = L*L*np.sqrt(3)/2
PHASES = {"-30": 2*np.pi*n/L, "90": 2*np.pi*m/L, "30": 2*np.pi*(n + m)/L}
UNIT = {"-30": np.array([np.cos(-np.pi/6), np.sin(-np.pi/6)]), "90": np.array([0., 1.]),
        "30": np.array([np.cos(np.pi/6), np.sin(np.pi/6)])}
KMAG = 2*np.pi/L*2/np.sqrt(3)


def energy(S, h):
    e = 0.0
    for sh in [(1, 0), (0, 1), (-1, 1)]:
        e += (S*np.roll(S, (-sh[0], -sh[1]), axis=(0, 1))).sum()
    return e - h*S[..., 2].sum()


def G(th, M): return np.array([np.sin(th).sum(), np.cos(th).sum() - M])
def Jac(th): return np.stack([np.cos(th), -np.sin(th)])


def proj(th, M):
    for _ in range(50):
        J = Jac(th); th = th - J.T @ np.linalg.solve(J @ J.T, G(th, M))
    return th


def tangent(th):
    J = Jac(th); t = np.cross(J[0], J[1]); return t/np.linalg.norm(t)


def trace_circle(M, start, ds=2e-3):
    """Points of the P0 circle through `start`, equally spaced in arclength (angle space)."""
    th = proj(np.array(start, float), M); p0 = th.copy(); t_prev = None; pts = [th.copy()]
    for k in range(10**6):
        t = tangent(th)
        if t_prev is not None and t @ t_prev < 0: t = -t
        th = proj(th + ds*t, M); t_prev = t; pts.append(th.copy())
        if k > 50 and np.linalg.norm((th - p0 + np.pi) % (2*np.pi) - np.pi) < 1.5*ds: break
    return np.array(pts[:-1]), ds


def spins(theta, phi=0.0):
    return np.stack([np.sin(theta)*np.cos(phi), np.sin(theta)*np.sin(phi), np.cos(theta)], -1)


def tensor(vals):
    """rho(u) = u.R.u from three directions -> 2x2 tensor."""
    A = np.array([[u[0]**2, 2*u[0]*u[1], u[1]**2] for u in UNIT.values()])
    a, b, c = np.linalg.solve(A, np.array(list(vals)))
    return np.array([[a, b], [b, c]])


def local_stiffness(pts, i, M, delta=0.02):
    """rho_ss (along the circle, per unit arclength) and rho_s (plane rotation) at point i."""
    h = 3*M; N = len(pts); th0 = pts[i]
    S0 = spins(th0[SUB]); E0 = energy(S0, h)
    # local quadratic model of the curve: theta(s0 + e) ~ th0 + e t + e^2/2 kappa
    t = (pts[(i + 1) % N] - pts[(i - 1) % N]); t = ((t + np.pi) % (2*np.pi) - np.pi)
    ds = np.linalg.norm(((pts[(i + 1) % N] - pts[i]) + np.pi) % (2*np.pi) - np.pi)
    t = t/(2*ds)
    kap = (((pts[(i + 1) % N] - pts[i]) + np.pi) % (2*np.pi) - np.pi) - (((pts[i] - pts[(i - 1) % N]) + np.pi) % (2*np.pi) - np.pi)
    kap = kap/ds**2
    rs, rp = [], []
    for key, f in PHASES.items():
        e = delta*np.cos(f)
        th = th0[SUB] + e*t[SUB] + 0.5*e**2*kap[SUB]
        dE = energy(spins(th), h) - E0
        rs.append(2*dE/(AREA*delta**2*KMAG**2/2))
        dEp = energy(spins(th0[SUB], delta*np.cos(f)), h) - E0
        rp.append(2*dEp/(AREA*delta**2*KMAG**2/2))
    return tensor(rs), tensor(rp)


def minima_on_circle(pts, M, kind):
    """Indices of the V (or Y) points: one transverse component equals -(sum of the others)/..."""
    sx = np.sin(pts)
    if kind == "V":   # two equal transverse components
        score = np.min(np.abs(np.stack([sx[:, 0] - sx[:, 1], sx[:, 1] - sx[:, 2], sx[:, 2] - sx[:, 0]])), 0)
    else:             # Y: one transverse component zero (that spin anti-parallel... along -z)
        score = np.min(np.abs(sx), 1)
    idx = [j for j in range(len(pts)) if score[j] <= score[j - 1] and score[j] <= score[(j + 1) % len(pts)] and score[j] < 1e-2]
    return idx


def analyse(M, nsample=36):
    if M > 1:
        a = np.arccos((M - 1)/2) if M < 3 else 0.0   # start near a V-like point
        start, kind = [0.8*a + 0.1, -0.8*a, 0.3], "V"
    else:
        start, kind = [np.pi - 0.2, 0.6, -1.4], "Y"
    pts, ds = trace_circle(M, start)
    N = len(pts); idx = np.linspace(0, N, nsample, endpoint=False).astype(int)
    sq, rho_s_pts = [], []
    for i in idx:
        Rss, Rpp = local_stiffness(pts, i, M)
        sq.append(np.sqrt(np.linalg.det(Rss))); rho_s_pts.append(np.sqrt(np.linalg.det(Rpp)))
    sq = np.array(sq); rho_s_pts = np.array(rho_s_pts)
    length = N*ds
    loop = np.sqrt(sq).mean()*length              # oint sqrt(rho_ss) ds
    rho_chi = (loop/(2*np.pi))**2
    w = np.sqrt(sq); rho_s_avg = (rho_s_pts*w).sum()/w.sum()
    mins = minima_on_circle(pts, M, kind)
    Rss_m, Rpp_m = local_stiffness(pts, mins[0], M)
    rho_s_min = np.sqrt(np.linalg.det(Rpp_m))
    aniso = np.linalg.eigvalsh(Rss_m); aniso = aniso[1]/aniso[0]
    formula = (np.sin(pts[mins[0]])**2).sum()/(2*np.sqrt(3))
    return dict(M=M, h=3*M, kind=kind, n_minima=len(mins), loop_length=length, rho_chi=rho_chi,
                rho_s_min=rho_s_min, rho_s_avg=rho_s_avg, rho_s_formula=formula,
                aniso_ss_at_min=aniso)


if __name__ == "__main__":
    print(" h     M   phase  minima  rho_chi  rho_s(min) rho_s(avg) formula  r=rho_s/rho_chi  anisotropy")
    for M in [0.2, 0.4, 0.6, 0.8, 0.9, 1.05, 1.1, 1.2, 1.35, 1.5, 1.67, 1.85, 2.0, 2.3, 2.6, 2.8, 2.9, 2.95]:
        d = analyse(M)
        print(f"{d['h']:5.2f} {M:5.2f}  {d['kind']}   {d['n_minima']:4d}   {d['rho_chi']:7.4f}  {d['rho_s_min']:8.4f}  "
              f"{d['rho_s_avg']:8.4f}  {d['rho_s_formula']:7.4f}   {d['rho_s_min']/d['rho_chi']:7.4f}       {d['aniso_ss_at_min']:6.3f}")
