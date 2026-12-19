import csv, math, os
import numpy as np

def solve_mhd_hartmann_fvm(ny=120, Ha=10.0):
    # Solve 1D FVM discretization of d^2 u / dy^2 - Ha^2 * u = -G_p on y in [-1, 1]
    dy = 2.0 / ny
    y = -1.0 + (np.arange(ny) + 0.5) * dy
    A = np.zeros((ny, ny))
    b = np.ones(ny) * dy  # -dp/dx = 1
    for i in range(ny):
        A[i, i] = (Ha * Ha) * dy
        if i > 0:
            A[i, i] += 1.0 / dy
            A[i, i - 1] -= 1.0 / dy
        else:
            A[i, i] += 2.0 / dy  # Dirichlet u(-1) = 0
        if i < ny - 1:
            A[i, i] += 1.0 / dy
            A[i, i + 1] -= 1.0 / dy
        else:
            A[i, i] += 2.0 / dy  # Dirichlet u(+1) = 0

    u_sim = np.linalg.solve(A, b)
    u_exact = (1.0 / (Ha * Ha)) * (1.0 - np.cosh(Ha * y) / math.cosh(Ha))
    l2_err = float(np.sqrt(np.mean((u_sim - u_exact) ** 2)) / np.max(u_exact))
    return {"Ha": Ha, "u_center_sim": float(u_sim[ny // 2]), "u_center_exact": float(u_exact[ny // 2]), "rel_l2_err": l2_err}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    rows = [solve_mhd_hartmann_fvm(120, ha) for ha in [2.0, 10.0, 25.0]]
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print("MHD Hartmann FVM Verification:", rows)
