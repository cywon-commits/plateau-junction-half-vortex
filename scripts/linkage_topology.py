"""Topology checks for planar linkage spaces P0(N, M) = {theta in T^N : sum sin = 0, sum cos = M}.
(1) number of connected components, (2) whether p and R_pi p (theta -> -theta) share a component,
(3) Euler characteristic for N = 4 via Morse critical points."""
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
rng = np.random.default_rng(0)

def G(th, M):
    return np.stack([np.sin(th).sum(-1), np.cos(th).sum(-1) - M], -1)

def project(th, M, it=60):
    for _ in range(it):
        g = G(th, M)                                  # (n,2)
        J = np.stack([np.cos(th), -np.sin(th)], 1)    # (n,2,N)
        JJt = J @ J.transpose(0, 2, 1)
        JJt += 1e-12*np.eye(2)
        lam = np.linalg.solve(JJt, g[..., None])
        th = th - (J.transpose(0, 2, 1) @ lam)[..., 0]
    ok = np.abs(G(th, M)).max(-1) < 1e-10
    return th[ok]

def emb(th):
    return np.concatenate([np.cos(th), np.sin(th)], -1)

def components(N, M, n=60000, k=10):
    th = project(rng.uniform(-np.pi, np.pi, (n, N)), M)
    th = np.concatenate([th, -th])                    # add mirror images explicitly
    m = len(th)//2
    X = emb(th)
    d, idx = cKDTree(X).query(X, k=k+1)
    cut = np.median(d[:, -1])*1.5
    r = np.repeat(np.arange(len(X)), k); c = idx[:, 1:].ravel(); w = d[:, 1:].ravel()
    keep = w < cut
    A = coo_matrix((np.ones(keep.sum()), (r[keep], c[keep])), shape=(len(X),)*2)
    nc, lab = connected_components(A, directed=False)
    sizes = np.bincount(lab)
    big = np.where(sizes > 0.01*len(X))[0]
    same = np.mean(lab[:m] == lab[m:])
    return len(big), same

# Euler characteristic of P0(4, M) by Morse theory: h = generic function, Lagrange critical points
def chi_morse(M, trials=40000):
    N = 4
    a = np.array([0.37, 1.91, -2.3, 0.8]); c = np.array([1.0, 0.61, 0.43, 0.29])
    def F(v):
        th, lam = v[:, :4], v[:, 4:]
        grad_h = -c*np.sin(th - a)
        Jc = np.stack([np.cos(th), -np.sin(th)], 1)
        r1 = grad_h - (Jc.transpose(0, 2, 1) @ lam[..., None])[..., 0]
        return np.concatenate([r1, G(th, M)], -1)
    v = np.concatenate([rng.uniform(-np.pi, np.pi, (trials, 4)), rng.normal(0, 1, (trials, 2))], -1)
    eps = 1e-6
    for _ in range(80):
        f = F(v)
        Jm = np.empty((len(v), 6, 6))
        for j in range(6):
            dv = np.zeros(6); dv[j] = eps
            Jm[:, :, j] = (F(v + dv) - F(v - dv))/(2*eps)
        try:
            step = np.linalg.solve(Jm, f[..., None])[..., 0]
        except np.linalg.LinAlgError:
            step = np.einsum('nij,nj->ni', np.linalg.pinv(Jm), f)
        nrm = np.linalg.norm(step, axis=1, keepdims=True)
        v = v - step*np.minimum(1, 0.5/np.maximum(nrm, 1e-12))
    ok = np.abs(F(v)).max(-1) < 1e-9
    v = v[ok]
    key = np.round(emb(v[:, :4]), 5)
    _, ui = np.unique(key, axis=0, return_index=True)
    v = v[ui]
    idxs = []
    for th, lam in zip(v[:, :4], v[:, 4:]):
        Hh = np.diag(-c*np.cos(th - a))
        Hg = lam[0]*np.diag(-np.sin(th)) + lam[1]*np.diag(-np.cos(th))
        Hs = Hh - Hg
        Jc = np.stack([np.cos(th), -np.sin(th)], 0)
        _, _, Vt = np.linalg.svd(Jc)
        T = Vt[2:].T
        ev = np.linalg.eigvalsh(T.T @ Hs @ T)
        idxs.append(int((ev < 0).sum()))
    cnt = np.bincount(idxs, minlength=3)
    return cnt, cnt[0] - cnt[1] + cnt[2]

if __name__ == "__main__":
    print("N  M     components   frac(p ~ R_pi p)")
    for N, Ms in [(3, [0.3, 0.7, 1.3, 2.0, 2.7]), (4, [0.5, 1.5, 2.5, 3.5]), (5, [0.5, 1.5, 2.5, 3.5, 4.5])]:
        for M in Ms:
            nc, same = components(N, M, n=20000 if N == 3 else 80000)
            print(N, f"{M:4.1f}", f"{nc:6d}", f"{same:14.3f}")

    for M in [1.0, 1.5, 2.5, 3.5]:
        cnt, chi = chi_morse(M)
        print(f"N=4 M={M}: critical points by index {cnt}, chi = {chi}")
