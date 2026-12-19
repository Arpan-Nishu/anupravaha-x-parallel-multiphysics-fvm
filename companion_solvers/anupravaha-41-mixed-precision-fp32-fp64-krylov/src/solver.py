import csv, os
import numpy as np

def run_mixed_precision_poisson():
    rng = np.random.default_rng(2026)
    n = 18
    N = n * n
    # Variable-jump anisotropic elliptic FVM matrix (condition number ~ 4e3)
    A64 = np.zeros((N, N), dtype=np.float64)
    for j in range(n):
        for i in range(n):
            u = j * n + i
            k_cell = 10000.0 if (i >= n // 2 and j >= n // 2) else 1.0
            for di, dj in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
                ni, nj = i + di, j + dj
                if 0 <= ni < n and 0 <= nj < n:
                    v = nj * n + ni
                    k_nb = 10000.0 if (ni >= n // 2 and nj >= n // 2) else 1.0
                    kh = 2.0 * k_cell * k_nb / (k_cell + k_nb)
                    A64[u, u] += kh
                    A64[u, v] -= kh
                else:
                    A64[u, u] += 2.0 * k_cell

    b64 = rng.uniform(-1.0, 1.0, size=N).astype(np.float64)
    b_norm = float(np.linalg.norm(b64))

    # Pure FP32 solve
    A32 = A64.astype(np.float32)
    x_fp32_only = np.linalg.solve(A32, b64.astype(np.float32)).astype(np.float64)
    res_fp32_only = float(np.linalg.norm(b64 - A64 @ x_fp32_only) / b_norm)

    # Mixed-precision FP32-factorization + FP64 residual iterative refinement (4 steps)
    x = x_fp32_only.copy()
    iters = 4
    for _ in range(iters):
        r64 = b64 - A64 @ x
        r_scale = float(np.linalg.norm(r64))
        if r_scale < 1e-16 * b_norm:
            break
        d32 = np.linalg.solve(A32, (r64 / r_scale).astype(np.float32))
        x = x + r_scale * d32.astype(np.float64)

    res_mixed = float(np.linalg.norm(b64 - A64 @ x) / b_norm)
    return {
        "n_dofs": N,
        "rel_res_pure_fp32": res_fp32_only,
        "rel_res_mixed_fp32_fp64": res_mixed,
        "precision_gain_x": res_fp32_only / max(res_mixed, 1e-17),
        "refinement_steps": iters,
    }

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_mixed_precision_poisson()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("Mixed-Precision FP32/FP64 Solver:", res)
