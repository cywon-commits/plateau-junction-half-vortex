"""Table II of the manuscript from the data files: T_c, exponents, the two relations, and the spin stiffness at T_c
(L = 96 and the two finite-size extrapolations). Writes data/table2_mc_summary.csv.
Inputs: data/mc_v_side_summary.npy (written by scripts/mc_summary.py from data/mc_fine.dat),
        data/mc_fine.dat, data/mc_stiffness.dat, data/mc_multicritical.dat (stiffness extrapolation).
Run from the repository root:  python scripts/make_table2.py
"""
import os, sys, io, contextlib, csv
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..")
sys.path.insert(0, HERE)
import mc_multicritical as mm

COLS = ["h", "Tc", "dTc", "eta_P", "d_eta_P", "eta_Q", "d_eta_Q", "eta_perp", "d_eta_perp", "inv_sum", "d_inv_sum",
        "rho_s_over_Tc_L96", "d_rho_s_over_Tc_L96"]


def rows():
    summ = np.load(os.path.join(ROOT, "data", "mc_v_side_summary.npy"))
    with contextlib.redirect_stdout(io.StringIO()):
        tab, _ = mm.task_a(); ext = {c["h"]: c for c in mm.task_c(tab)}
    out = []
    for r in summ:
        if r[0] not in ext: continue
        d = dict(zip(COLS, r)); e = ext[r[0]]
        d.update(quarter_sum=(d["eta_P"] + d["eta_Q"])/4, eta_ratio=d["eta_P"]/d["eta_Q"],
                 rho_extrap_log=e["Rinf"], d_rho_extrap_log=e["dRinf"], rho_extrap_linear=e["Rlin"], d_rho_extrap_linear=e["dRlin"])
        out.append(d)
    return out


if __name__ == "__main__":
    out = rows(); keys = list(out[0].keys())
    with open(os.path.join(ROOT, "data", "table2_mc_summary.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(keys)
        for d in out: w.writerow([f"{d[k]:.4f}" for k in keys])
    for d in out:
        print(f"h={d['h']:.0f}  Tc={d['Tc']:.3f}({d['dTc']:.3f})  eta_P={d['eta_P']:.2f}({d['d_eta_P']:.2f})  eta_Q={d['eta_Q']:.2f}({d['d_eta_Q']:.2f})  "
              f"eta_perp={d['eta_perp']:.2f}({d['d_eta_perp']:.2f})  1/eP+1/eQ={d['inv_sum']:.1f}({d['d_inv_sum']:.1f})  (eP+eQ)/4={d['quarter_sum']:.3f}  "
              f"rho/Tc(96)={d['rho_s_over_Tc_L96']:.2f}({d['d_rho_s_over_Tc_L96']:.2f})  extrap log={d['rho_extrap_log']:.2f}({d['d_rho_extrap_log']:.2f}) "
              f"linear={d['rho_extrap_linear']:.2f}({d['d_rho_extrap_linear']:.2f})  eP/eQ={d['eta_ratio']:.2f}")
