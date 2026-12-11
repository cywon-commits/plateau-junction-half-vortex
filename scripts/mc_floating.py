"""Task B of requests/mc-followup-for-claude-code.md: is there a floating phase D between the
Z6 unlocking (eta_P = 4/9) and the half-junction transition (1/eta_P + 1/eta_Q = 4) at h = 6-8?

Data: data/mc_floating.dat (random start), data/mc_floating_vstart.dat (V-state start); block
lines carry 14 moments, the last two being C3 = <cos 3 alpha> (alpha = arg mP) and <cos 6 chi>
(from Psi_K' conj Psi_K). "#tau" lines give the integrated autocorrelation time of |mP|^2.

Steps
  1. Start-state check: for every (h, T, L), compare E, S_P, xi_P/L, C3 and rho_s between the two
     starts; |difference| > 2.5 sigma in any of them -> the point is discarded (and listed).
     Points with n_meas < 1000 tau_int are flagged ("*") but kept.
  2. Accepted points: blocks of both starts are pooled (40 blocks).
  3. Per T: slope s of ln|C3| versus ln L (L >= 96), eta_P and eta_Q from ln S versus ln L
     (L >= 72), 1/eta_P + 1/eta_Q, xi_P/L per L.
  4. T_a: (i) -s = 2 (C3 L^2 scale invariant, the Gaussian unlocking point where 9 eta_P/2 = 2),
           (ii) eta_P = 4/9, (iii) crossing of C3 L^2 for the two largest L.
     T_h: 1/eta_P + 1/eta_Q = 4, and the Potts xi/L crossing of the largest pairs.
Usage: python scripts/mc_floating.py   (writes figures/fig_mc_floating.png)
"""
import os, sys
import numpy as np
from collections import defaultdict
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..")
sys.path.insert(0, HERE)
from mc_analysis import load, jack, obs

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

D = lambda f: os.path.join(ROOT, "data", f)
NSIG = 2.5


def load_tau(paths):
    tau = defaultdict(dict)
    for p in paths:
        if not os.path.exists(p): continue
        for line in open(p):
            if not line.startswith("#tau"): continue
            f = line.split()
            L, h, T, st = int(f[1]), float(f[2]), float(f[3]), int(f[4])
            tau[(h, T, L)][st] = (float(f[6]), float(f[7]), int(f[9]))
    return tau


def obs_ext(L, T):
    base = obs(L, T)
    # 0 S_perp 1 S_P 2 S_Q 3 U_P 4 xiP/L 5 rho_s 6 U_Q 7 E 8 C3 9 cos6chi
    return lambda m: np.concatenate([base(m), [m[0], m[12], m[13]]])


CHECK = {"E": 7, "S_P": 1, "xiP/L": 4, "C3": 8, "rho_s": 5}


def fit_slope(Ls, v, e):
    x = np.log(Ls); y = np.log(v); w = (v/e)**2
    A = np.vstack([x, np.ones_like(x)]).T*np.sqrt(w)[:, None]
    sol = np.linalg.lstsq(A, y*np.sqrt(w), rcond=None)[0]
    return sol[0], np.sqrt(np.linalg.inv(A.T @ A)[0, 0])


def first_cross(Ts, y, level):
    d = np.asarray(y) - level; ok = np.isfinite(d)
    Ts, d = np.asarray(Ts)[ok], d[ok]
    i = np.where(d[:-1]*d[1:] < 0)[0]
    if len(i) == 0: return np.nan
    i = i[0]; return Ts[i] - d[i]*(Ts[i + 1] - Ts[i])/(d[i + 1] - d[i])


def analyse():
    R = load([D("mc_floating.dat")]); V = load([D("mc_floating_vstart.dat")]) if os.path.exists(D("mc_floating_vstart.dat")) else {}
    tau = load_tau([D("mc_floating.dat"), D("mc_floating_vstart.dat")])
    keys = sorted(set(R) | set(V))
    tab, status, report = {}, {}, []
    for k in keys:
        h, T, L = k
        fn = obs_ext(L, T)
        a = jack(R[k], fn) if k in R and len(R[k]) >= 4 else None
        b = jack(V[k], fn) if k in V and len(V[k]) >= 4 else None
        taus = tau.get(k, {}); tmax = max([t[0] for t in taus.values()], default=np.nan)
        nmeas = min([t[2] for t in taus.values()], default=0)
        short = bool(np.isfinite(tmax) and nmeas < 1000*tmax)
        if a is not None and b is not None:
            z = {n: abs(a[0][i] - b[0][i])/max(np.hypot(a[1][i], b[1][i]), 1e-300) for n, i in CHECK.items()}
            bad = [n for n, zz in z.items() if zz > NSIG]
            report.append((k, z, bad, tmax, nmeas, short))
            if bad:
                status[k] = "discarded"; continue
            tab[k] = jack(np.vstack([R[k], V[k]]), fn); status[k] = "short" if short else "ok"
        else:
            only = a if a is not None else b
            if only is None: continue
            tab[k] = only; status[k] = "single-start" + (",short" if short else "")
            report.append((k, None, [], tmax, nmeas, short))
    return tab, status, report


def summarise(tab, status):
    hs = sorted({k[0] for k in tab}); out = []
    for h in hs:
        Ts = np.array(sorted({k[1] for k in tab if k[0] == h}))
        Lall = sorted({k[2] for k in tab if k[0] == h})
        rows = []
        for T in Ts:
            Ls = [L for L in Lall if (h, T, L) in tab]
            g = lambda i, LL: (np.array([tab[(h, T, L)][0][i] for L in LL]), np.array([tab[(h, T, L)][1][i] for L in LL]))
            big = [L for L in Ls if L >= 96]; mid = [L for L in Ls if L >= 72]
            c3, c3e = g(8, big)
            s3 = fit_slope(big, np.abs(c3), c3e) if len(big) >= 2 and np.all(np.abs(c3) > 2*c3e) else (np.nan, np.nan)
            eP = fit_slope(mid, *g(1, mid)) if len(mid) >= 2 else (np.nan, np.nan)
            eQ = fit_slope(mid, *g(2, mid)) if len(mid) >= 2 else (np.nan, np.nan)
            eta_P, eta_Q = 2 - eP[0], 2 - eQ[0]
            rows.append(dict(T=T, Ls=Ls, s3=s3[0], ds3=s3[1], eP=eta_P, deP=eP[1], eQ=eta_Q, deQ=eQ[1],
                             G=1/eta_P + 1/eta_Q, dG=np.hypot(eP[1]/eta_P**2, eQ[1]/eta_Q**2),
                             flags={L: status.get((h, T, L), "missing") for L in Lall}))
        # transition estimates
        s3 = np.array([r["s3"] for r in rows]); eP = np.array([r["eP"] for r in rows]); G = np.array([r["G"] for r in rows])
        Ta_slope = first_cross(Ts, -s3, 2.0)
        Ta_eta = first_cross(Ts, eP, 4/9)
        Th_G = first_cross(Ts, G, 4.0)
        cross = {}
        pairs = [(L1, L2) for L1, L2 in ((96, 192), (72, 144), (48, 96)) if all((h, T, L) in tab for T in Ts for L in (L1, L2))]
        for L1, L2 in pairs:
            cross[(L1, L2)] = first_cross(Ts, [tab[(h, T, L2)][0][4] - tab[(h, T, L1)][0][4] for T in Ts], 0.0)
            # C3 L^2 crossing
            c = [abs(tab[(h, T, L2)][0][8])*L2**2 - abs(tab[(h, T, L1)][0][8])*L1**2 for T in Ts]
            cross[("C3L2", L1, L2)] = first_cross(Ts, c, 0.0)
        out.append(dict(h=h, Ts=Ts, Ls=Lall, rows=rows, Ta_slope=Ta_slope, Ta_eta=Ta_eta, Th_G=Th_G, cross=cross))
    return out


def figure(tab, summ):
    INK, TEAL, ORANGE, GREY = "#14213D", "#1F6F78", "#B04A12", "#8A8F98"
    n = len(summ)
    fig, ax = plt.subplots(4, n, figsize=(4.3*n, 13), squeeze=False)
    for j, s in enumerate(summ):
        h, Ts, Ls = s["h"], s["Ts"], s["Ls"]
        shade = dict(zip(Ls, ["#C9CED6", "#9AA3B0", "#6B7686", "#3E4A5E", INK][-len(Ls):]))
        a = ax[0, j]
        for L in Ls:
            TT = [T for T in Ts if (h, T, L) in tab]
            v = np.array([abs(tab[(h, T, L)][0][8]) for T in TT]); e = np.array([tab[(h, T, L)][1][8] for T in TT])
            a.errorbar(TT, v, e, fmt="o-", ms=3, color=shade[L], label=f"L={L}")
        a.set_yscale("log"); a.set_ylim(1e-3, 1.2)
        a.set_title(f"h = {h:g}: |C₃| = |⟨cos 3α⟩|", fontsize=10); a.set_xlabel("T")
        if j == 0: a.legend(fontsize=7, frameon=False)
        b = ax[1, j]
        for L in Ls:
            TT = [T for T in Ts if (h, T, L) in tab]
            v = [tab[(h, T, L)][0][4] for T in TT]; e = [tab[(h, T, L)][1][4] for T in TT]
            b.errorbar(TT, v, e, fmt="o-", ms=3, color=shade[L])
            bad = [T for T in TT if "short" in s["rows"][list(Ts).index(T)]["flags"].get(L, "")]
            if bad: b.plot(bad, [tab[(h, T, L)][0][4] for T in bad], "x", color=ORANGE, ms=7)
        b.set_title(f"h = {h:g}: Potts ξ_P/L  (× = n_meas < 1000 τ)", fontsize=10); b.set_xlabel("T")
        c = ax[2, j]; R = s["rows"]
        c.errorbar(Ts, [r["eP"] for r in R], [r["deP"] for r in R], fmt="o-", color=ORANGE, label="η_P (L ≥ 72)")
        c.errorbar(Ts, [-r["s3"]*2/9 for r in R], [r["ds3"]*2/9 for r in R], fmt="s:", color=TEAL, ms=4,
                   label="(2/9)·(−d ln|C₃|/d ln L), L ≥ 96")
        c.axhline(4/9, color=GREY, ls="--", lw=1); c.text(Ts[0], 4/9 + 0.01, "4/9", color=GREY, fontsize=8)
        c.set_ylim(0, 1.2); c.set_title(f"h = {h:g}: η_P(T)", fontsize=10); c.set_xlabel("T"); c.legend(fontsize=7, frameon=False)
        d = ax[3, j]
        d.errorbar(Ts, [r["G"] for r in R], [r["dG"] for r in R], fmt="o-", color=INK)
        d.axhline(4, color=ORANGE, ls="--", lw=1); d.set_ylim(0, 12)
        for key, col, ls in ((s["Ta_slope"], TEAL, ":"), (s["Th_G"], ORANGE, "-")):
            if np.isfinite(key):
                for axx in (a, b, c, d): axx.axvline(key, color=col, ls=ls, lw=1)
        d.set_title(f"h = {h:g}: 1/η_P + 1/η_Q  (dotted T_a, solid T_h)", fontsize=10); d.set_xlabel("T")
    fig.tight_layout()
    fig.savefig(os.path.join(ROOT, "figures", "fig_mc_floating.png"), dpi=140)


if __name__ == "__main__":
    tab, status, report = analyse()
    print("Start-state check (z = |random - V| / sigma for", ", ".join(CHECK), f"; discard if any > {NSIG})")
    for k, z, bad, tmax, nm, short in report:
        zs = " ".join(f"{z[n]:4.1f}" for n in CHECK) if z else "single start"
        print(f"  h={k[0]:g} T={k[1]:.5f} L={k[2]:3d} | z: {zs} | tau={tmax:8.1f} n/tau={nm/tmax if tmax else np.nan:9.0f}"
              f"{' SHORT' if short else ''}{' DISCARDED: ' + ','.join(bad) if bad else ''}")
    summ = summarise(tab, status)
    for s in summ:
        print(f"\nh = {s['h']:g}   L = {s['Ls']}")
        print("    T     | xi_P/L per L                     | |C3| per L                          | dln|C3|/dlnL (L>=96) | eta_P     eta_Q     | 1/eP+1/eQ")
        for r in s["rows"]:
            T = r["T"]
            xs = " ".join(f"{tab[(s['h'], T, L)][0][4]:.3f}" if (s['h'], T, L) in tab else "  -  " for L in s["Ls"])
            cs = " ".join(f"{abs(tab[(s['h'], T, L)][0][8]):.4f}" if (s['h'], T, L) in tab else "  -   " for L in s["Ls"])
            fl = "".join("*" if "short" in v else ("x" if v == "discarded" else ".") for v in r["flags"].values())
            print(f"  {T:.5f} | {xs:32s} | {cs:35s} | {r['s3']:6.2f}({r['ds3']:.2f})        | {r['eP']:.3f}({r['deP']:.3f}) {r['eQ']:.3f}({r['deQ']:.3f}) | {r['G']:5.2f}({r['dG']:.2f})  {fl}")
        cr = "  ".join(f"{k}: {v:.4f}" for k, v in s["cross"].items())
        print(f"  T_a: -dln|C3|/dlnL = 2 at {s['Ta_slope']:.4f};  eta_P = 4/9 at {s['Ta_eta']:.4f}")
        print(f"  T_h: 1/eta_P + 1/eta_Q = 4 at {s['Th_G']:.4f};  crossings {cr}")
    figure(tab, summ)
