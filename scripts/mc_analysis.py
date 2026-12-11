"""Analysis of mc_triangular_field output (block lines). Jackknife over blocks.
Columns after (L, h, T, block): 0 E, 1 E^2, 2 S_perp, 3 S_perp^2-ish, 4 S_P, 5 |mP|^4/N^2, 6 S_P(K+q),
7 S_Q2, 8 |Q2|^4/N^2, 9 <-d2E/dq2>/A, 10 <(dE/dq)^2>/A, 11 Re Psi_K Psi_K'^*.
"""
import sys
import numpy as np
from collections import defaultdict


def load(paths):
    data = defaultdict(list)
    for p in paths:
        for line in open(p):
            f = line.split()
            if len(f) < 16: continue
            L, h, T = int(f[0]), float(f[1]), float(f[2])
            data[(h, T, L)].append([float(x) for x in f[4:]])
    return {k: np.array(v) for k, v in data.items()}


def jack(blocks, fn):
    n = len(blocks); full = fn(blocks.mean(0))
    js = np.array([fn(np.delete(blocks, i, 0).mean(0)) for i in range(n)])
    return full, np.sqrt((n - 1)*((js - js.mean(0))**2).sum(0))


def obs(L, T):
    q = 2*np.pi/L*2/np.sqrt(3)
    def fn(m):
        xi = np.sqrt(max(m[4]/m[6] - 1, 0))/(2*np.sin(q/2))
        return np.array([m[2], m[4], m[7], 1 - m[5]/(2*m[4]**2), xi/L, m[9] - m[10]/T,
                         1 - m[8]/(2*m[7]**2)])
    return fn

NAMES = ["S_perp", "S_P", "S_Q", "U_P", "xiP/L", "rho_s", "U_Q"]


def table(data):
    out = {}
    for (h, T, L), b in data.items():
        out[(h, T, L)] = jack(b, obs(L, T))
    return out


def eta(tab, h, T, L1, L2, k):
    (a, ea), (b, eb) = tab[(h, T, L1)], tab[(h, T, L2)]
    e = 2 - np.log(b[k]/a[k])/np.log(L2/L1)
    de = np.sqrt((ea[k]/a[k])**2 + (eb[k]/b[k])**2)/np.log(L2/L1)
    return e, de


if __name__ == "__main__":
    data = load(sys.argv[1:]); tab = table(data)
    hs = sorted({k[0] for k in tab}); Ls = sorted({k[2] for k in tab})
    for h in hs:
        Ts = sorted({k[1] for k in tab if k[0] == h})
        print(f"\nh = {h}   pairs {Ls}")
        print("    T    | xiP/L per L            | U_P per L              | rho_s/T per L        | eta_P  eta_Q  eta_perp (largest pair) | 1/eP+1/eQ  (eP+eQ)/4")
        for T in Ts:
            have = [L for L in Ls if (h, T, L) in tab]
            xs = " ".join(f"{tab[(h, T, L)][0][4]:.3f}" for L in have)
            us = " ".join(f"{tab[(h, T, L)][0][3]:.3f}" for L in have)
            rs = " ".join(f"{tab[(h, T, L)][0][5]/T:.3f}" for L in have)
            if len(have) >= 2:
                L1, L2 = have[-2], have[-1]
                eP, dP = eta(tab, h, T, L1, L2, 1); eQ, dQ = eta(tab, h, T, L1, L2, 2); e1, d1 = eta(tab, h, T, L1, L2, 0)
                G = 1/eP + 1/eQ if eP > 0 and eQ > 0 else np.nan
                print(f"  {T:.4f} | {xs:22s} | {us:22s} | {rs:20s} | {eP:5.3f}({dP:.3f}) {eQ:5.3f}({dQ:.3f}) {e1:5.3f}({d1:.3f}) | {G:6.2f}   {(eP + eQ)/4:5.3f}")
