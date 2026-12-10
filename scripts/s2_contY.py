import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))  # run from data/
import sys, pickle
from s2_triangular import *
seed = int(sys.argv[1]); b = 0.05; L = 96; tri = Tri(L)
res = pickle.load(open("s2.pkl", "rb"))
S, h, E = res[("Y", seed)]
dom = tri.domains("junction"); sz = np.where(tri.sub == dom, -1.0, 1.0); hpin = np.where(tri.rim, 2.0*sz, 0.0)
for k in range(4):
    S = tri.relax(S, h, b, hpin, steps=50000, dt=0.08)
    F = tri.field(S, h, b, hpin); F -= np.einsum("...i,...i", F, S)[..., None]*S
    print(seed, k, "max torque %.2e" % np.abs(F[tri.inside]).max(), "E=%.4f" % (tri.energy_density(S, h, b)*tri.inside).sum(), flush=True)
pickle.dump((S, h), open(f"s2_Y{seed}.pkl", "wb"))
