import csv, os
import numpy as np

def solve_thermosolutal_slot(N_B):
    nx = 400
    dx = 1.0 / nx
    xc = -0.5 + (np.arange(nx) + 0.5) * dx
    # Conduction/diffusion profiles across differentially heated/salted vertical slot x in [-0.5, 0.5]
    T = -xc
    C = -xc
    # Solve -v'' = Gr * (T - N_B * C), v(-0.5) = v(0.5) = 0
    Gr = 120.0
    A = np.zeros((nx, nx))
    b = Gr * (T - N_B * C) * dx
    for i in range(nx):
        gw = (2.0 / dx) if i == 0 else (1.0 / dx)
        ge = (2.0 / dx) if i == nx - 1 else (1.0 / dx)
        A[i, i] = gw + ge
        if i > 0: A[i, i - 1] = -gw
        if i < nx - 1: A[i, i + 1] = -ge
    v = np.linalg.solve(A, b)
    v_ex = (Gr / 6.0) * (1.0 - N_B) * xc * ((xc**2) - 0.25)
    return float(np.max(np.abs(v))), float(np.max(np.abs(v - v_ex)))

def run_thermosolutal_benchmark():
    vmax_pure, err0 = solve_thermosolutal_slot(N_B=0.0)
    vmax_aid, err_m1 = solve_thermosolutal_slot(N_B=-1.0)
    vmax_opp, _ = solve_thermosolutal_slot(N_B=+1.0)
    return {"vmax_pure_thermal": vmax_pure, "vmax_aiding": vmax_aid, "vmax_opposing_cancel": vmax_opp, "max_fvm_err": max(err0, err_m1)}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_thermosolutal_benchmark()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Double-Diffusive Thermosolutal Slot:", res)
