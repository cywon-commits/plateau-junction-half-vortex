"""N = 3: curvature flux of the mechanical U(1) connection over one chirality hemisphere D+ of
B = X(M)/U(1). Coordinates on D+: (zA, zB), zC = M - zA - zB; transverse parts form a triangle.
Plaquette flux = arg of the product of transverse overlaps (gauge invariant). Expect |flux| = pi*e."""
import numpy as np
def config(zA, zB, M):
    zC = M - zA - zB
    z = np.stack([zA, zB, zC]); ok = (np.abs(z) < 1).all(0)
    r = np.sqrt(np.clip(1 - z**2, 0, None))
    a, b, c = r
    ok &= (a + b > c) & (b + c > a) & (c + a > b)
    # triangle: uA = a, uB = b e^{i beta}, uC = -(uA+uB), |uC| = c  ->  cos(beta) = (c^2-a^2-b^2)/(2ab)
    cb = np.clip((c**2 - a**2 - b**2)/(2*a*b + 1e-300), -1, 1)
    beta = np.arccos(cb)                       # beta in (0, pi): positive chirality sheet
    uA = a + 0j; uB = b*np.exp(1j*beta); uC = -(uA + uB)
    return np.stack([uA, uB, uC]), ok
def flux(M, n=1500):
    g = np.linspace(-1, 1, n)
    ZA, ZB = np.meshgrid(g, g, indexing='ij')
    u, ok = config(ZA, ZB, M)
    def ov(x, y): return (x*np.conj(y)).sum(0)
    u00, u10, u11, u01 = u[:, :-1, :-1], u[:, 1:, :-1], u[:, 1:, 1:], u[:, :-1, 1:]
    okp = ok[:-1, :-1] & ok[1:, :-1] & ok[1:, 1:] & ok[:-1, 1:]
    w = ov(u00, u10)*ov(u10, u11)*ov(u11, u01)*ov(u01, u00)
    return np.angle(w)[okp].sum()
if __name__ == "__main__":
    for M in [0.3, 0.6, 0.9, 1.2, 1.8, 2.5]:
        a, b, c = (flux(M, n)/np.pi for n in (750, 1500, 3000))
        ext = c - (c - b)**2/((c - b) - (b - a))      # boundary error ~ n^(-1/2): Aitken extrapolation
        print(f"M={M}: hemisphere flux / pi = {a:+.4f}, {b:+.4f}, {c:+.4f} (n = 750, 1500, 3000) -> {ext:+.4f}")
