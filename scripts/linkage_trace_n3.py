"""N = 3: trace the planar linkage curve P0(M) from a start point by continuation.
Reports whether the mirror image R_pi p (theta -> -theta) lies on the same closed curve,
and the fraction of the loop at which it is reached."""
import numpy as np
def G(th, M): return np.array([np.sin(th).sum(), np.cos(th).sum() - M])
def Jac(th): return np.stack([np.cos(th), -np.sin(th)])
def proj(th, M):
    for _ in range(30):
        J = Jac(th); th = th - J.T @ np.linalg.solve(J @ J.T, G(th, M))
    return th
def wrap(d): return (d + np.pi) % (2*np.pi) - np.pi
def trace(M, ds=2e-3):
    rng = np.random.default_rng(1)
    p0 = proj(rng.uniform(-1, 1, 3) + np.array([2.0, 0.3, -1.0]), M)
    th = p0.copy(); t_prev = None; hit = None; s = 0.0
    for n in range(2000000):
        J = Jac(th); t = np.cross(J[0], J[1]); t /= np.linalg.norm(t)
        if t_prev is not None and t @ t_prev < 0: t = -t
        th = proj(th + ds*t, M); t_prev = t; s += ds
        if hit is None and np.linalg.norm(wrap(th + p0)) < 2*ds: hit = s
        if n > 50 and np.linalg.norm(wrap(th - p0)) < 1.5*ds: break
    return s, hit
if __name__ == "__main__":
  for M in [0.2, 0.5, 0.9, 1.1, 1.5, 2.5, 2.9]:
    s, hit = trace(M)
    print(f"M={M}: loop length {s:.3f}, mirror image on same loop: {hit is not None}" + (f" at fraction {hit/s:.3f}" if hit else ""))
