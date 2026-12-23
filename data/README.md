# Data

All files needed to redraw the figures and to rebuild Table II of the manuscript. Units: J = 1, lattice spacing = 1.
Nothing here is post-processed by hand; every derived file names the script that wrote it.

## Which file feeds which figure or table

| Item | Script | Input files |
| --- | --- | --- |
| Fig. 1 (states, linkage curves) | `figures/fig1_model.py` | none (analytic) |
| Fig. 2 (junction maps, winding) | `figures/fig2_junction.py` | `junction_configurations.npz` |
| Fig. 3 (hemisphere flux) | `figures/fig3_flux.py` | none (computes; result saved as `euler_flux_vs_M.npy`) |
| Fig. 4 (coupling plane, bare r) | `figures/fig4_sequence.py` | `v_side_bare_stiffness.npy` |
| Fig. 5 (h = 5 and h = 2) | `figures/fig5_mc.py` | `mc_fine.dat`, `mc_y_control.dat` |
| Fig. 6 (plateau-like window) | `figures/fig6_window.py` | `mc_multicritical.dat` |
| Table II | `scripts/make_table2.py` | `mc_v_side_summary.npy`, `mc_fine.dat`, `mc_stiffness.dat`, `mc_multicritical.dat` → `table2_mc_summary.csv` |
| Sec. V D (Y side) | `scripts/mc_y_control.py` | `mc_y_control.dat` |
| Appendix C (walls) | `scripts/wall_stability.py`, `scripts/wall_a1_direction.py`, `scripts/wall_hessian.py` | none (compute) |
| Appendix C (junction core) | `scripts/junction_phi2_winding.py` | `s2.pkl` (first relaxations), `junction_configurations.npz` holds the converged ones |
| Appendix D (window near saturation) | `scripts/mc_floating.py` | `mc_floating.dat`, `mc_floating_vstart.dat` |
| Appendix E (N = 4) | `scripts/linkage_topology.py`, `scripts/n4_wall_tensions.py` | none (compute) |

## Monte Carlo files (`mc_*.dat`)

Written by `src/mc_triangular_field.c` (model: H = J Σ S·S − h Σ Sᶻ on an L × L rhombus with periodic boundaries; one
sweep = one Metropolis update and four overrelaxation updates of every spin). One line per block of measurements:

    L  h  T  block  m0 ... m13

| Column | Block average of |
| --- | --- |
| m0, m1 | energy per site E/N and (E/N)² |
| m2, m3 | transverse structure factor (|Ψ_K|² + |Ψ_K′|²)/2N and (|Ψ_K|⁴ + |Ψ_K′|⁴)/2N² |
| m4, m5 | Potts structure factor |m_P|²/N and |m_P|⁴/N² |
| m6 | Potts structure factor at K + q_min (for the second-moment correlation length) |
| m7, m8 | quadrupole structure factor |Φ₂|²/N and |Φ₂|⁴/N² |
| m9, m10 | the two terms of the spin stiffness for twists about the field: ρ_s = m9 − m10/T |
| m11 | Re Ψ_K Ψ_K′* |
| m12 | cos 3α, α = arg m_P |
| m13 | cos 6χ from the relative phase of Ψ_K and Ψ_K′ |

`mc_coarse.dat` and `mc_fine.dat` were written before the last two columns were added and have 12 columns of averages. Lines that start with `#tau` give
the integrated autocorrelation time of |m_P|²/N: `#tau L h T start seed tau dtau window nmeas`.
Analysis (jackknife over blocks): `scripts/mc_analysis.py`.

| File | Fields h | Sizes L | Sweeps (equilibration + measurement) | Job list |
| --- | --- | --- | --- | --- |
| `mc_coarse.dat` | 4, 5, 6, 8 | 24, 48 | 3×10³ + 1.2×10⁴ | `coarse_jobs.txt` |
| `mc_fine.dat` | 4, 5, 6, 8 | 24–96 | 10⁴ + 4×10⁴ | `fine_jobs.txt` |
| `mc_stiffness.dat` | 5, 6 | 144 | 2×10⁴ + 8×10⁴ | `stiffness_jobs.txt` |
| `mc_multicritical_coarse.dat` | 3.3, 3.5, 3.7, 4 | 24, 48 | 3×10³ + 1.2×10⁴ | `multicritical_coarse_jobs.txt` |
| `mc_multicritical.dat` | 3.3, 3.5, 3.7, 4 | 36–144 | 2×10⁴ + 8×10⁴ | `multicritical_jobs.txt` |
| `mc_floating_coarse.dat` | 7 | 24, 48 | 3×10³ + 1.2×10⁴ | `floating_coarse_jobs.txt` |
| `mc_floating.dat` | 6, 7, 8 | 48–192 | 5×10⁴ + 2×10⁵, random start | `floating_jobs.txt` (lines with start = 0) |
| `mc_floating_vstart.dat` | 6, 7, 8 | 48–192 | same, started from the V state | `floating_jobs.txt` (lines with start = 1) |
| `mc_y_control_coarse.dat` | 2 | 24, 48 | 2×10⁴ + 10⁵ | `y_control_coarse_jobs.txt` |
| `mc_y_control.dat` | 2 | 48, 72, 96 | 2×10⁴ + 10⁵ | `y_control_jobs.txt` |

Each line of a job list is the argument list of the program: `L h T ntherm nmeas nblock seed [start [tau]]`.
To repeat a run: `gcc -O3 -march=native -o mc src/mc_triangular_field.c -lm`, then `scripts/run_jobs.sh data/<jobs>.txt out.dat`.
The data at h = 8 are not equilibrated at the lowest temperatures and are not used in the manuscript.

## Derived tables

| File | Content | Written by |
| --- | --- | --- |
| `mc_v_side_summary.npy` | one row per field: h, T_c, error, η_P, error, η_Q, error, η_⊥, error, 1/η_P + 1/η_Q, error, ρ_s/T_c at L = 96, error | `scripts/mc_summary.py data/mc_fine.dat` |
| `table2_mc_summary.csv` | Table II with both stiffness extrapolations (header row names the columns) | `scripts/make_table2.py` |
| `v_side_bare_stiffness.npy` | 66 rows: h, M = h/3, length ℓ of the linkage curve, ρ_χ, ρ_s at the V (or Y) state, ρ_s averaged over the curve, r = ρ_s/ρ_χ | `scripts/v_side_stiffness.py` |
| `euler_flux_vs_M.npy` | 12 rows: M, flux/π on a 3000 × 3000 grid, extrapolated flux/π | `figures/fig3_flux.py` (`data()`) |

## Spin configurations (zero temperature, b = 0.05)

`junction_configurations.npz` (NumPy, no pickle) holds the converged three-wall junctions on a disc cut from a
96 × 96 lattice (site (i, j) at x = i + j/2, y = √3 j/2; sublattice = (i − j) mod 3; see `src/s2_triangular.py`):

| Array | Shape | Content |
| --- | --- | --- |
| `spins_V_h3.5`, `field_V_h3.5` | (96, 96, 3), scalar | V phase, h = 3.5; quadrupole winding −1 |
| `spins_Y_h1.9`, `field_Y_h1.9` | (96, 96, 3), scalar | Y phase, h = 1.9, lowest energy; winding 0 |
| `spins_Y_h1.9_metastable`, `field_Y_h1.9_metastable` | (96, 96, 3), scalar | Y phase with a trapped integer vortex; winding 2 |

The `s2*.pkl` files are the same kind of data as Python pickles of `(spins, h)` or, for `s2.pkl`, a dictionary
`{(phase, seed): (spins, h, energy)}` of the first, less converged relaxations (three seeds each for Y, plateau, V).
They are kept because the older scripts read them: `s2_V0.pkl` = `spins_V_h3.5`, `s2_Yuni.pkl` = `spins_Y_h1.9`,
`s2_Y1.pkl` = `spins_Y_h1.9_metastable`; `s2_V2.pkl` and `s2_Y2.pkl` are second runs that converged to the same
states; `s2_Yuni_L192.pkl` is the Y junction on a 192 × 192 lattice. Load pickles only from a source you trust.
