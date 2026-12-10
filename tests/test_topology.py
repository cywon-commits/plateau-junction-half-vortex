"""Fast checks of the topological statements (N = 3)."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts"))
import numpy as np
from linkage_trace_n3 import trace
from euler_flux import flux

def test_mirror_image_on_same_loop_only_above_plateau():
    assert trace(0.5, ds=5e-3)[1] is None            # Y side: two circles
    s, hit = trace(1.5, ds=5e-3)                     # V side: one circle, mirror image half-way
    assert hit is not None and abs(hit/s - 0.5) < 0.01

def test_hemisphere_flux_is_pi_times_euler_number():
    def ext(M):
        a, b, c = (flux(M, n)/np.pi for n in (400, 800, 1600))
        return c - (c - b)**2/((c - b) - (b - a))
    assert abs(ext(0.6) + 2) < 0.05                  # e = -2
    assert abs(ext(1.8) - 1) < 0.05                  # e = +1
