import csv, os
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

def build_2d_poisson(nx=36):
    n = nx * nx
    e = np.ones(nx)
    T = sparse.diags([-e[:-1], 2 * e, -e[:-1]], [-1, 0, 1], format="csr")
    I = sparse.eye(nx, format="csr")
    A = sparse.kron(I, T, format="csr") + sparse.kron(T, I, format="csr")
    # Aggregate 2x2 cells into coarse blocks for Galerkin P^T A P AMG preconditioner
    nc_1d = nx // 2
    rows, cols = [], []
    for j in range(nx):
        for i in range(nx):
            rows.append(j * nx + i)
            cols.append((j // 2) * nc_1d + (i // 2))
    P = sparse.csr_matrix((np.ones(n), (rows, cols)), shape=(n, nc_1d * nc_1d))
    R = P.T.tocsr()
    Ac = (R @ A @ P).tocsc()
    return A, P, R, Ac

def run_krylov_amg_benchmark(nx=36, tol=1e-10):
    A, P, R, Ac = build_2d_poisson(nx)
    n = A.shape[0]
    x_true = np.sin(np.linspace(0.1, 3.0, n))
    b = A @ x_true
    b_norm = np.linalg.norm(b)
    inv_diag = 1.0 / A.diagonal()

    # 1. Jacobi-PCG
    x = np.zeros(n)
    r = b.copy()
    z = inv_diag * r
    p = z.copy()
    rz = float(np.dot(r, z))
    it_jacobi = 0
    for k in range(1, 500):
        Ap = A @ p
        alpha = rz / float(np.dot(p, Ap))
        x += alpha * p
        r -= alpha * Ap
        if np.linalg.norm(r) / b_norm < tol:
            it_jacobi = k
            break
        z = inv_diag * r
        rz_new = float(np.dot(r, z))
        p = z + (rz_new / rz) * p
        rz = rz_new

    # 2. Two-Level Galerkin AMG-Preconditioned CG
    def amg_apply(v):
        # Pre-smooth (2 damped Jacobi sweeps, omega = 2/3)
        u = (2.0 / 3.0) * inv_diag * v
        u = u + (2.0 / 3.0) * inv_diag * (v - A @ u)
        rc = R @ (v - A @ u)
        ec = spsolve(Ac, rc)
        u = u + P @ ec
        u = u + (2.0 / 3.0) * inv_diag * (v - A @ u)
        return u

    x2 = np.zeros(n)
    r2 = b.copy()
    z2 = amg_apply(r2)
    p2 = z2.copy()
    rz2 = float(np.dot(r2, z2))
    it_amg = 0
    for k in range(1, 500):
        Ap = A @ p2
        alpha = rz2 / float(np.dot(p2, Ap))
        x2 += alpha * p2
        r2 -= alpha * Ap
        if np.linalg.norm(r2) / b_norm < tol:
            it_amg = k
            break
        z2 = amg_apply(r2)
        rz2_new = float(np.dot(r2, z2))
        p2 = z2 + (rz2_new / rz2) * p2
        rz2 = rz2_new

    return {
        "dof": n,
        "jacobi_pcg_iters": it_jacobi,
        "amg_pcg_iters": it_amg,
        "iter_speedup": it_jacobi / max(it_amg, 1),
        "amg_rel_err": float(np.linalg.norm(x2 - x_true) / np.linalg.norm(x_true)),
    }

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_krylov_amg_benchmark()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("Krylov-AMG Benchmark:", res)
