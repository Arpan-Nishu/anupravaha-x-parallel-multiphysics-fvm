import csv, os
import numpy as np

def run_deflated_pcg_multiphase():
    n = 24
    N = n * n
    # Two-phase 100,000:1 high-contrast coefficient jump (multiple isolated liquid/metal inclusions!)
    inv_rho = np.ones((n, n))
    for j in range(n):
        for i in range(n):
            x, y = (i + 0.5) / n, (j + 0.5) / n
            if np.hypot(x - 0.35, y - 0.35) < 0.20 or np.hypot(x - 0.70, y - 0.68) < 0.18:
                inv_rho[i, j] = 1.0e-5

    A = np.zeros((N, N))
    for j in range(n):
        for i in range(n):
            u = j * n + i
            c0 = inv_rho[i, j]
            for di, dj in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
                ni, nj = i + di, j + dj
                if 0 <= ni < n and 0 <= nj < n:
                    v = nj * n + ni
                    ch = 2.0 * c0 * inv_rho[ni, nj] / (c0 + inv_rho[ni, nj])
                    A[u, u] += ch; A[u, v] -= ch
                else:
                    A[u, u] += 2.0 * c0

    rng = np.random.default_rng(2026)
    b = rng.normal(size=N)
    M_inv = 1.0 / np.diag(A)

    # 1. Standard Jacobi-PCG
    x_cg = np.zeros(N)
    r = b.copy(); z = M_inv * r; p = z.copy(); rz = float(r @ z)
    b_norm = float(np.linalg.norm(b))
    it_pcg = 800
    for k in range(1, 800):
        Ap = A @ p
        alpha = rz / float(p @ Ap)
        x_cg += alpha * p; r -= alpha * Ap
        if np.linalg.norm(r) / b_norm < 1e-10:
            it_pcg = k; break
        z = M_inv * r; rz_n = float(r @ z)
        p = z + (rz_n / rz) * p; rz = rz_n

    # 2. Nicolaides Deflated PCG with 8x8 subdomain aggregates + isolated inclusion indicators Z
    Z_cols = []
    for bx in range(8):
        for by in range(8):
            v = np.zeros((n, n))
            v[bx * 3 : (bx + 1) * 3, by * 3 : (by + 1) * 3] = 1.0
            Z_cols.append(v.ravel())
    inc1 = np.array([1.0 if (inv_rho[i, j] < 0.01 and i < n // 2) else 0.0 for j in range(n) for i in range(n)])
    inc2 = np.array([1.0 if (inv_rho[i, j] < 0.01 and i >= n // 2) else 0.0 for j in range(n) for i in range(n)])
    Z_cols.extend([inc1, inc2])
    Z_raw = np.column_stack(Z_cols)
    U_z, s_z, _ = np.linalg.svd(Z_raw, full_matrices=False)
    Z = U_z[:, s_z > 1e-8]
    E_inv = np.linalg.inv(Z.T @ A @ Z)
    proj_P = lambda vec: vec - A @ (Z @ (E_inv @ (Z.T @ vec)))
    proj_PT = lambda vec: vec - Z @ (E_inv @ (Z.T @ (A @ vec)))

    x0_coarse = Z @ (E_inv @ (Z.T @ b))
    r = proj_P(b)
    x_tilde = np.zeros(N)
    z = proj_PT(M_inv * r); p = z.copy(); rz = float(r @ z)
    it_dpcg = 800
    for k in range(1, 800):
        Ap = proj_P(A @ p)
        alpha = rz / float(p @ Ap)
        x_tilde += alpha * p; r -= alpha * Ap
        if np.linalg.norm(r) / b_norm < 1e-10:
            it_dpcg = k; break
        z = proj_PT(M_inv * r); rz_n = float(r @ z)
        p = z + (rz_n / rz) * p; rz = rz_n

    x_def = x0_coarse + proj_PT(x_tilde)
    true_res = float(np.linalg.norm(b - A @ x_def) / b_norm)
    return {"iters_jacobi_pcg": it_pcg, "iters_deflated_pcg": it_dpcg, "speedup_x": it_pcg / it_dpcg, "deflated_true_rel_res": true_res}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_deflated_pcg_multiphase()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Deflated PCG High-Contrast Multiphase:", res)
