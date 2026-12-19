import csv, os
import numpy as np

def run_cutcell_small_cell_benchmark():
    nx = 50
    dx = 1.0 / nx
    alpha_cut = 1.0e-3  # Tiny cut-cell fraction at right reflecting/periodic interface!
    vol = np.full(nx, dx)
    vol[-1] = alpha_cut * dx

    xc = (np.arange(nx) + 0.5) * dx
    u0 = 1.0 + 0.4 * np.exp(-((xc - 0.35) ** 2) / (0.08**2))
    c_adv = 1.0
    dt = 0.80 * dx / c_adv  # Full Cartesian CFL = 0.80 (800x larger than cut-cell CFL!)

    # 1. Unmerged explicit upwind on periodic ring with tiny cell nx-1 -> unstable blowup
    u_unmerged = u0.copy()
    for _ in range(18):
        flux_R = c_adv * u_unmerged
        flux_L = np.roll(flux_R, 1)
        u_unmerged = u_unmerged - (dt / vol) * (flux_R - flux_L)
    max_unmerged = float(np.max(np.abs(u_unmerged)))

    # 2. Conservative cell-merging: merge tiny cell (nx-1) with neighbor (nx-2) into macro-volume V_M = vol[-2] + vol[-1]
    u_merged = u0.copy()
    mass0 = float(np.sum(vol * u_merged))
    for _ in range(120):
        # Homogenize merged pair conservatively before flux update
        v_pair = vol[-2] + vol[-1]
        u_pair = (vol[-2] * u_merged[-2] + vol[-1] * u_merged[-1]) / v_pair
        u_merged[-2] = u_pair
        u_merged[-1] = u_pair

        flux_R = c_adv * u_merged
        flux_L = np.roll(flux_R, 1)
        u_next = u_merged.copy()
        u_next[:-2] = u_merged[:-2] - (dt / vol[:-2]) * (flux_R[:-2] - flux_L[:-2])
        # Macro-cell update across external faces (left of nx-2 and right of nx-1)
        u_macro = u_pair - (dt / v_pair) * (flux_R[-1] - flux_L[-2])
        u_next[-2] = u_macro
        u_next[-1] = u_macro
        u_merged = u_next

    mass_end = float(np.sum(vol * u_merged))
    return {
        "alpha_cut": alpha_cut,
        "cartesian_cfl": 0.80,
        "unmerged_max_amp": min(max_unmerged, 1e30),
        "merged_max_amp": float(np.max(u_merged)),
        "mass_conservation_err": abs(mass_end - mass0),
    }

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_cutcell_small_cell_benchmark()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("Cut-Cell Small-Cell Merging Benchmark:", res)
