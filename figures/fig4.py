import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))  # run from data/
import pickle, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
from s2_triangular import Tri
res = pickle.load(open("s2.pkl", "rb"))
for s in (0, 2):
    S, h = pickle.load(open(f"s2_V{s}.pkl", "rb")); res[("Vc", s)] = (S, h, None)
for s in (1, 2):
    S, h = pickle.load(open(f"s2_Y{s}.pkl", "rb")); res[("Yc", s)] = (S, h, None)
tri = Tri(96)
def fields(S):
    kap, xc, yc, ok, down, St = tri.plane_axis(S)
    z2 = ((St[..., 0] + 1j*St[..., 1])**2).sum(-1)          # headless transverse axis (label free)
    ii = np.indices(down.shape); g = lambda k: St[ii[0], ii[1], (down+k) % 3]
    psiY = (g(1)[..., 0]-g(2)[..., 0]) + 1j*(g(1)[..., 1]-g(2)[..., 1])
    return z2, psiY, xc, yc, ok, down
def winding(psi, xc, yc, ok, radius, npts=720):
    tree = cKDTree(np.stack([xc[ok], yc[ok]], -1)); p = psi[ok]
    ang = np.linspace(0, 2*np.pi, npts, endpoint=False)
    idx = tree.query_ball_point(np.stack([radius*np.cos(ang), radius*np.sin(ang)], -1), r=2.0)
    z = np.array([p[i].mean() for i in idx])
    return np.angle(z[np.r_[1:npts, 0]]/z).sum()/(2*np.pi), np.abs(z).min()
print("axis winding (units of 2pi) on loops R=6,10,18,26  [value, min |z2| on loop]")
for key in [("Yc", 1), ("Yc", 2), ("Vc", 0), ("Vc", 2)]:
    z2, psiY, xc, yc, ok, down = fields(res[key][0])
    print(key, [(R, round(winding(z2, xc, yc, ok, R)[0]/2, 2), round(winding(z2, xc, yc, ok, R)[1], 3)) for R in (6, 10, 18, 26)],
          "| vector psi_Y winding:", [round(winding(psiY, xc, yc, ok, R)[0], 2) for R in (10, 18, 26)] if key[0] == "Yc" else "")
cases = [(("plateau", 2), "plateau, h=2.7"), (("Yc", 2), "Y phase, h=1.9"), (("Yc", 1), "Y phase, h=1.9 (metastable, ΔE≈+0.53: integer vortex trapped at junction)"), (("Vc", 2), "V phase, h=3.5")]
fig, axs = plt.subplots(3, 4, figsize=(19, 13.8))
cm3 = matplotlib.colors.ListedColormap(["#4477aa", "#ddcc77", "#cc6677"])
for c, (key, lab) in enumerate(cases):
    z2, psiY, xc, yc, ok, down = fields(res[key][0]); m = ok
    amp = np.sqrt(np.abs(z2)); th = np.angle(z2)/2
    ax = axs[0, c]
    ax.scatter(xc[m], yc[m], c=down[m], cmap=cm3, s=7, marker="h", vmin=-.5, vmax=2.5)
    ax.set_title(f"{lab}\nZ3 domain: which sublattice (A/B/C) is 'down'", fontsize=10)
    ax = axs[1, c]
    sc = ax.scatter(xc[m], yc[m], c=amp[m], cmap="viridis", s=7, marker="h", vmin=0); plt.colorbar(sc, ax=ax, fraction=0.046)
    ax.set_title("transverse amplitude  |Σ_α (S_α^⊥)²|^½", fontsize=10)
    ax = axs[2, c]
    mm = m & (amp > 0.05)
    sc = ax.scatter(xc[mm], yc[mm], c=th[mm], cmap="twilight", s=7, marker="h", vmin=-np.pi/2, vmax=np.pi/2); plt.colorbar(sc, ax=ax, fraction=0.046)
    # director sticks
    sel = mm & (tri.i % 6 == 0) & (tri.j % 6 == 0)
    ax.quiver(xc[sel], yc[sel], np.cos(th[sel]), np.sin(th[sel]), headlength=0, headaxislength=0, pivot="mid", scale=28, width=0.004, color="k")
    w = winding(z2, xc, yc, ok, 18)[0]/2
    ax.set_title("transverse axis angle (mod π)" + (f";  winding around junction = {w:+.1f}" if key[0] != "plateau" else "  (walls only)"), fontsize=10)
    for a in axs[:, c]: a.set_aspect("equal"); a.set_xticks([]); a.set_yticks([])
plt.tight_layout(); plt.savefig("../figures/fig4_plateau_Y_V_junction.png", dpi=105)
