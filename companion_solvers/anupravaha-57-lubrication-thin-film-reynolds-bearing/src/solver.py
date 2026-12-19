import csv, os
import numpy as np

def run_reynolds_bearing_fvm():
    mu, U, L = 0.035, 4.0, 0.08
    h2, k_ratio = 50e-6, 2.18
    h1 = k_ratio * h2
    nx = 240
    dx = L / nx
    xf = np.linspace(0.0, L, nx + 1)
    xc = 0.5 * (xf[:-1] + xf[1:])
    hf = h1 - (h1 - h2) * (xf / L)

    # Conservative FVM: [(hf_{i+1}^3 (p_{i+1}-p_i)/dx) - (hf_i^3 (p_i-p_{i-1})/dx)] = 6*mu*U*(hf_{i+1} - hf_i)
    A = np.zeros((nx, nx))
    b = 6.0 * mu * U * (hf[1:] - hf[:-1])
    for i in range(nx):
        gw = (hf[i] ** 3) / (0.5 * dx if i == 0 else dx)
        ge = (hf[i + 1] ** 3) / (0.5 * dx if i == nx - 1 else dx)
        A[i, i] = -(gw + ge)
        if i > 0: A[i, i - 1] = gw
        if i < nx - 1: A[i, i + 1] = ge
    p = np.linalg.solve(A, b)
    W_num = float(np.sum(p) * dx)
    W_ex = (6.0 * mu * U * L**2 / (((k_ratio - 1.0) ** 2) * (h2**2))) * (np.log(k_ratio) - 2.0 * (k_ratio - 1.0) / (k_ratio + 1.0))
    return {"load_fvm_N_per_m": W_num, "load_exact_N_per_m": float(W_ex), "load_rel_err": abs(W_num - W_ex) / W_ex}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_reynolds_bearing_fvm()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Reynolds Thin-Film Lubrication:", res)
