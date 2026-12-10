"""N = 4 sublattices, all pairs equivalent: E = (J/2)|sum S|^2 - h sum Sz - b sum_{i<j} (S_i.S_j)^2.
(a) ground states with full 3D freedom (are they coplanar? 2:2 or 3:1?)
(b) b << J wall tensions on the planar linkage surface P0(M): Jacobi length  int sqrt(W - Wmin) dl
    between minima, by Dijkstra on a point cloud. Minima are labelled by pattern and mirror sign."""
import numpy as np, itertools
from scipy.optimize import minimize
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from linkage_topology import project, emb
rng = np.random.default_rng(5)
unit = lambda v: v/np.linalg.norm(v, axis=-1, keepdims=True)
pairs = list(itertools.combinations(range(4), 2))

def ground3d(h, b=0.02, tries=300):
    def e(x):
        S = unit(x.reshape(4, 3)); t = S.sum(0)
        return 0.5*t@t - h*S[:, 2].sum() - b*sum((S[i]@S[j])**2 for i, j in pairs)
    res = [minimize(e, rng.normal(size=12), method='BFGS', options={'gtol': 1e-11}) for _ in range(tries)]
    emin = min(r.fun for r in res)
    out = set()
    for r in res:
        if r.fun < emin + 1e-8:
            S = unit(r.x.reshape(4, 3))
            vol = max(abs(S[i] @ np.cross(S[j], S[k])) for i, j, k in itertools.combinations(range(4), 3))
            d = np.round(sorted(S[i]@S[j] for i, j in pairs), 3)
            out.add((tuple(d), round(vol, 5), tuple(np.round(np.sort(S[:, 2]), 3))))
    return emin, out

print("(a) ground states with 3D freedom, b = 0.02")
for h in (1.0, 1.5, 2.5, 3.0, 3.5):
    emin, out = ground3d(h)
    for d, vol, sz in out:
        print(f"  h={h}: pair dot products {d}, max triple product {vol}, Sz {sz}")

def W(th):
    return -sum(np.cos(th[..., i] - th[..., j])**2 for i, j in pairs)

def minima(M):
    def f(t):
        g = np.array([np.sin(t).sum(), np.cos(t).sum() - M]); return W(t) + 200*(g@g)
    pts = []
    for _ in range(400):
        t0 = project(rng.uniform(-np.pi, np.pi, (1, 4)), M)
        if len(t0) == 0: continue
        r = minimize(lambda t: W(t), t0[0], constraints=[{'type': 'eq', 'fun': lambda t: [np.sin(t).sum(), np.cos(t).sum() - M]}], method='SLSQP', options={'ftol': 1e-14, 'maxiter': 500})
        if r.success: pts.append((r.fun, (r.x + np.pi) % (2*np.pi) - np.pi))
    wmin = min(p[0] for p in pts)
    uniq = []
    for w, t in pts:
        if w < wmin + 1e-7 and all(np.linalg.norm(emb(t) - emb(u)) > 1e-3 for u in uniq): uniq.append(t)
    return wmin, uniq

def label(t):
    # group sublattices with equal angle; sign = sign of sin(theta) of sublattice 0 (mirror label)
    groups = []
    for i in range(4):
        for g in groups:
            if abs(np.angle(np.exp(1j*(t[i] - t[g[0]])))) < 1e-3: g.append(i); break
        else: groups.append([i])
    name = "|".join("".join(str(i + 1) for i in g) for g in sorted(groups, key=lambda g: (len(g), g)))
    return name, ('+' if np.sin(t[0]) > 0 else '-')

def tensions(M, n=160000, k=14):
    wmin, mins = minima(M)
    th = project(rng.uniform(-np.pi, np.pi, (n, 4)), M)
    th = np.concatenate([np.array(mins), th])
    X = emb(th); w = np.sqrt(np.clip(W(th) - wmin, 0, None))
    d, idx = cKDTree(X).query(X, k=k + 1)
    r = np.repeat(np.arange(len(X)), k); c = idx[:, 1:].ravel(); dist = d[:, 1:].ravel()
    wt = dist*0.5*(w[r] + w[c]) + 1e-12
    A = coo_matrix((wt, (r, c)), shape=(len(X),)*2).tocsr(); A = A.maximum(A.T)
    nm = len(mins)
    D, pred = dijkstra(A, directed=False, indices=np.arange(nm), return_predecessors=True)
    labs = [label(t) for t in mins]
    print(f"\n(b) M = {M}: Wmin = {wmin:.5f}, {nm} minima on P0:", ", ".join(f"{a}{s}" for a, s in labs))
    src = 0
    print(f"   Jacobi length from {labs[src][0]}{labs[src][1]} (smaller = lower wall tension); 'via' = other minima the best path passes")
    for j in np.argsort(D[src, :nm]):
        if j == src: continue
        path = []; q = j
        while q != src and q >= 0: path.append(q); q = pred[src, q]
        P = X[path]
        via = [f"{labs[m][0]}{labs[m][1]}" for m in range(nm) if m not in (src, j) and np.linalg.norm(P - X[m], axis=1).min() < 0.08]
        print(f"     -> {labs[j][0]}{labs[j][1]:2s}  length {D[src, j]:.4f}   via {via if via else '-'}")

if __name__ == "__main__":
    for M in (1.0, 1.5, 2.5, 3.0, 3.5):
        tensions(M)
