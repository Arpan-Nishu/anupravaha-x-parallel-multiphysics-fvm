import csv, os
import numpy as np

def run_powerlaw_channel_fvm():
    n_idx, K, G, H = 0.50, 1.0, 2.0, 1.0
    ny = 120
    dy = H / ny  # Solve half-channel [0, H] with symmetry du/dy(0) = 0 and no-slip u(H) = 0
    yf = np.linspace(0.0, H, ny + 1)
    yc = 0.5 * (yf[:-1] + yf[1:])
    u = 1.0 - (yc / H) ** 2

    for _ in range(120):
        du_f = np.zeros(ny + 1)
        du_f[0] = 0.0
        du_f[1:-1] = np.abs(u[1:] - u[:-1]) / dy
        du_f[-1] = np.abs(0.0 - u[-1]) / (0.5 * dy)
        mu_f = K * (np.maximum(du_f, 1e-7) ** (n_idx - 1.0))

        A = np.zeros((ny, ny))
        b = np.full(ny, G * dy)
        for i in range(ny):
            if i > 0:
                gs = mu_f[i] / dy
                A[i, i] += gs; A[i, i - 1] -= gs
            gn = mu_f[i + 1] / (0.5 * dy if i == ny - 1 else dy)
            A[i, i] += gn
            if i < ny - 1: A[i, i + 1] -= gn
        u_new = np.linalg.solve(A, b)
        u = 0.5 * u_new + 0.5 * u

    u_ex = (n_idx / (n_idx + 1.0)) * ((G / K) ** (1.0 / n_idx)) * (H ** ((n_idx + 1.0) / n_idx) - yc ** ((n_idx + 1.0) / n_idx))
    rel_l2 = float(np.sqrt(np.mean((u - u_ex) ** 2)) / u_ex[0])
    return {"powerlaw_n": n_idx, "u_max_fvm": float(u[0]), "u_max_exact": float(u_ex[0]), "rel_l2_err": rel_l2}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_powerlaw_channel_fvm()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Ostwald Power-Law Non-Newtonian FVM:", res)
