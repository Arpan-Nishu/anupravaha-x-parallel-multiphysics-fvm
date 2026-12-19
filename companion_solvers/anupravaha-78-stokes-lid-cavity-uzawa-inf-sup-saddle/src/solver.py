import csv, os
import numpy as np

def run_stokes_uzawa_cavity():
    n = 16
    h = 1.0 / n
    # Staggered MAC: u(n-1, n) interior vertical faces, v(n, n-1) interior horizontal faces, p(n, n) cells
    nu_dof = (n - 1) * n
    nv_dof = n * (n - 1)
    np_dof = n * n

    # Build discrete -Laplacian on u and v, and divergence D on [u; v]
    Au = np.zeros((nu_dof, nu_dof))
    bu = np.zeros(nu_dof)
    idx_u = lambda i, j: i * n + j  # i in 0..n-2 (x = (i+1)h), j in 0..n-1 (y = (j+0.5)h)
    for i in range(n - 1):
        for j in range(n):
            r = idx_u(i, j)
            Au[r, r] += 2.0 / h**2
            if i > 0: Au[r, idx_u(i - 1, j)] -= 1.0 / h**2
            if i < n - 2: Au[r, idx_u(i + 1, j)] -= 1.0 / h**2
            # y-neighbors (ghost wall at j=0 u=0 => +3/h^2, ghost lid at j=n-1 u=1 => +3/h^2 and rhs +2/h^2)
            if j == 0:
                Au[r, r] += 3.0 / h**2
            else:
                Au[r, r] += 1.0 / h**2; Au[r, idx_u(i, j - 1)] -= 1.0 / h**2
            if j == n - 1:
                Au[r, r] += 3.0 / h**2; bu[r] += 2.0 * 1.0 / h**2
            else:
                Au[r, r] += 1.0 / h**2; Au[r, idx_u(i, j + 1)] -= 1.0 / h**2

    Av = np.zeros((nv_dof, nv_dof))
    idx_v = lambda i, j: i * (n - 1) + j  # i in 0..n-1, j in 0..n-2
    for i in range(n):
        for j in range(n - 1):
            r = idx_v(i, j)
            Av[r, r] += 2.0 / h**2
            if j > 0: Av[r, idx_v(i, j - 1)] -= 1.0 / h**2
            if j < n - 2: Av[r, idx_v(i, j + 1)] -= 1.0 / h**2
            if i == 0: Av[r, r] += 3.0 / h**2
            else: Av[r, r] += 1.0 / h**2; Av[r, idx_v(i - 1, j)] -= 1.0 / h**2
            if i == n - 1: Av[r, r] += 3.0 / h**2
            else: Av[r, r] += 1.0 / h**2; Av[r, idx_v(i + 1, j)] -= 1.0 / h**2

    Du = np.zeros((np_dof, nu_dof))
    Dv = np.zeros((np_dof, nv_dof))
    for i in range(n):
        for j in range(n):
            rp = i * n + j
            if i < n - 1: Du[rp, idx_u(i, j)] += 1.0 / h
            if i > 0: Du[rp, idx_u(i - 1, j)] -= 1.0 / h
            if j < n - 1: Dv[rp, idx_v(i, j)] += 1.0 / h
            if j > 0: Dv[rp, idx_v(i, j - 1)] -= 1.0 / h

    Au_inv = np.linalg.inv(Au)
    Av_inv = np.linalg.inv(Av)
    p = np.zeros(np_dof)
    for _ in range(110):
        u = Au_inv @ (bu + Du.T @ p)
        v = Av_inv @ (Dv.T @ p)
        div = Du @ u + Dv @ v
        p -= 1.0 * div
        p -= p.mean()

    max_div = float(np.max(np.abs(div)))
    # Check creeping-Stokes left-right symmetry: v(0, j) == -v(n-1, j)
    v_grid = v.reshape(n, n - 1)
    sym_err = float(np.max(np.abs(v_grid[0, :] + v_grid[-1, :])))
    return {"grid_n": n, "max_divergence": max_div, "stokes_symmetry_err": sym_err}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_stokes_uzawa_cavity()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Creeping Stokes Uzawa MAC Solver:", res)
