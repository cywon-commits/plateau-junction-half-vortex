"""Figure: analytic phase diagram of the V side.
(a) Coulomb-gas plane (B, A) = (rho_chi/T, rho_s/T): phases and heating rays A = r B.
(b) r = rho_s/rho_chi versus h (bare), thresholds 1/4, 1/3, 7/9.
(c) Bare transition temperatures versus h (upper bounds), with reported Monte Carlo points.
Run from the repository root: python figures/fig_v_side_phase_diagram.py
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
d = np.load(os.path.join(ROOT, "data", "v_side_bare_stiffness.npy"))
h, M, l, rc, rs, ra, r = d.T
V, Y = M > 1, M < 1
pi = np.pi
INK, TEAL, ORANGE, GREY = "#14213D", "#1F6F78", "#B04A12", "#8A8F98"

fig, ax = plt.subplots(1, 3, figsize=(16.5, 5.2), gridspec_kw=dict(width_ratios=[1.05, 1, 1.25]))

# (a) coupling plane
a = ax[0]
B, A = np.meshgrid(np.linspace(0, 4, 801), np.linspace(0, 4, 801))
phase = np.full(B.shape, 0)                                   # 0 = P
phase[(A > 2/pi) & (A + B > 8/pi) & (B > 9/(2*pi))] = 1     # V
phase[(A < 2/pi) & (B > 8/pi)] = 2                           # Pi (plateau-like)
phase[(B < 9/(2*pi)) & (A + B > 8/pi) & (A > 2/pi) & (B > 2/pi)] = 3   # D floating
phase[(B < 2/pi) & (A > 8/pi)] = 4                           # N nematic
cols = ["#F2EFE8", "#F6D9C6", "#D9E2EC", "#F9EEDA", "#E5F1F1"]
a.contourf(B, A, phase, levels=np.arange(-0.5, 5), colors=cols)
a.contour(B, A, phase, levels=np.arange(0.5, 4.5), colors=INK, linewidths=1.2)
for name, (x, y) in {"V": (3.1, 2.9), "Π": (3.3, 0.3), "D": (0.95, 2.6), "N": (0.25, 3.5), "P": (0.5, 0.5)}.items():
    a.text(x, y, name, fontsize=17, color=INK, ha="center", va="center", weight="bold")
for rr, hh, c in [(0.11, 3.5, TEAL), (0.29, 4.4, GREY), (0.51, 5.5, ORANGE), (0.90, 8.1, "#6B4E9B")]:
    bb = np.linspace(0.05, 4/max(1, rr), 50)
    a.plot(bb, rr*bb, color=c, lw=1.8)
    a.annotate("", xy=(0.9*1.2, 0.9*1.2*rr), xytext=(1.7*1.2, 1.7*1.2*rr), arrowprops=dict(arrowstyle="->", color=c, lw=1.8))
    a.text(3.95, rr*3.95 + 0.06, f"h = {hh}", color=c, fontsize=10, ha="right")
a.text(2.2, 0.08, "A = 2/π", fontsize=9, color=INK)
a.text(1.62, 0.98, "A+B = 8/π", fontsize=9, color=INK, rotation=-42)
a.set_xlim(0, 4); a.set_ylim(0, 4)
a.set_xlabel(r"$B=\rho_\chi/T$ (linkage-circle stiffness)"); a.set_ylabel(r"$A=\rho_s/T$ (spin-plane stiffness)")
a.set_title("(a) Coulomb-gas phases; heating moves along rays to the origin", fontsize=11)

# (b) ratio
b = ax[1]
b.plot(h[V], r[V], color=ORANGE, lw=2.2, label="V side ($q=6$, coupled)")
b.plot(h[Y], r[Y], color=TEAL, lw=2.2, label="Y side ($q=3$, decoupled)")
for thr, lab in [(0.25, "1/4"), (1/3, "1/3"), (7/9, "7/9")]:
    b.axhline(thr, color=GREY, ls="--", lw=1)
    b.text(0.1, thr + 0.015, lab, color=GREY, fontsize=10)
hv = h[V]; rv = r[V]
def cross(t):
    i = np.where((rv[:-1] - t)*(rv[1:] - t) < 0)[0][0]
    return hv[i] + (t - rv[i])*(hv[i+1] - hv[i])/(rv[i+1] - rv[i])
h14, h13, h79 = cross(0.25), cross(1/3), cross(7/9)
for x0, x1, txt in [(3, h14, "V→Π→P"), (h14, h13, "← V→P (integer-vortex\n    triggered)"), (h13, h79, "V→P\n(half-junction)"), (h79, 9, "V→D→P")]:
    b.axvspan(x0, x1, color=["#D9E2EC", "#EEE7DA", "#F6D9C6", "#F9EEDA"][[3, h14, h13, h79].index(x0)], alpha=0.6, lw=0)
    yy = {3: 0.97, h14: 0.71, h13: 0.97, h79: 0.97}[x0]
    b.text((x0 + x1)/2 if x0 != h14 else x1 + 0.05, yy, txt, ha="center" if x0 != h14 else "left", va="top", fontsize=9, color=INK)
b.axvline(3, color=INK, lw=1)
b.set_xlim(0, 9); b.set_ylim(0, 1.0)
b.set_xlabel(r"$h/J$"); b.set_ylabel(r"$r=\rho_s/\rho_\chi$ (bare, $T=0$, $b\to0$)")
b.legend(loc="upper left", bbox_to_anchor=(0.0, 0.62), fontsize=9, frameon=False)
b.set_title("(b) The stiffness ratio decides the sequence", fontsize=11)

# (c) bare temperatures
c = ax[2]
T1 = pi*rs/2; Th = pi*(rs + rc)/8; Ta = 2*pi*rc/9; TPi = pi*rc/8
TPY = pi*rc/2
seg = lambda m: np.ma.masked_where(~m, np.ones_like(h))
c.plot(h[Y], T1[Y], color=TEAL, lw=2, label=r"BKT, $\rho_s=2T/\pi$")
m1 = V & (r < 1/3); m2 = V & (r < 0.25); m3 = V & (r > 1/3); m4 = V & (r > 7/9)
c.plot(h[m1], T1[m1], color=TEAL, lw=2)
c.plot(h[m2], TPi[m2], color=GREY, lw=2, label=r"Potts out of Π, $\rho_\chi=8T/\pi$")
c.plot(h[m3], Th[m3], color=ORANGE, lw=2.4, label=r"half-junction, $\rho_s+\rho_\chi=8T/\pi$")
c.plot(h[m4], Ta[m4], color="#6B4E9B", lw=2, label=r"lock-in, $\rho_\chi=9T/2\pi$")
c.scatter([2, 2, 5, 3.2], [0.364, 0.138, 0.212, 0.31], s=40, facecolors="none", edgecolors=INK, zorder=5,
          label="Seabra et al. 2011 (reported)")
c.axvline(3, color=INK, lw=1)
c.text(1.4, 0.03, "Y", fontsize=14, color=TEAL, weight="bold"); c.text(6.2, 0.03, "V", fontsize=14, color=ORANGE, weight="bold")
c.set_xlim(0, 9); c.set_ylim(0, 1.0)
c.set_xlabel(r"$h/J$"); c.set_ylabel(r"$T/J$ (bare: upper bounds)")
c.legend(fontsize=8.5, frameon=False, loc="upper right")
c.set_title("(c) Bare transition temperatures", fontsize=11)

fig.tight_layout()
out = os.path.join(ROOT, "figures", "fig_v_side_phase_diagram.png")
fig.savefig(out, dpi=150)
print(out, f"h(r=1/4) = {h14:.2f}, h(r=1/3) = {h13:.2f}, h(r=7/9) = {h79:.2f}")
