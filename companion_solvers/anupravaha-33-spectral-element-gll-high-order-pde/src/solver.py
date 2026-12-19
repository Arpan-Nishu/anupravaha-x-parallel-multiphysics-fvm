import csv, os
import numpy as np
from numpy.polynomial import legendre as leg

def gll_nodes_weights_diff(N):
    # GLL nodes: -1, +1, and roots of L_N'(xi)
    c = np.zeros(N + 1)
    c[-1] = 1.0
    dc = leg.legder(c)
    interior = np.sort(leg.legroots(dc))
    xi = np.concatenate(([-1.0], interior, [1.0]))
    LN = leg.legval(xi, c)
    w = 2.0 / (N * (N + 1) * (LN**2))

    D = np.zeros((N + 1, N + 1))
    for i in range(N + 1):
        for j in range(N + 1):
            if i != j:
                D[i, j] = (LN[i] / LN[j]) / (xi[i] - xi[j])
    D[0, 0] = -N * (N + 1) / 4.0
    D[N, N] = N * (N + 1) / 4.0
    return xi, w, D

def solve_sem_helmholtz(E, N, lam=2.0):
    xi, w, D = gll_nodes_weights_diff(N)
    h = 1.0 / E
    K_loc = (2.0 / h) * (D.T @ np.diag(w) @ D)
    M_loc = (0.5 * h) * np.diag(w)

    n_glob = E * N + 1
    A = np.zeros((n_glob, n_glob))
    x_glob = np.zeros(n_glob)
    for e in range(E):
        idx = np.arange(e * N, (e + 1) * N + 1)
        x_glob[idx] = e * h + 0.5 * h * (xi + 1.0)
        A[np.ix_(idx, idx)] += K_loc + lam * M_loc

    # Exact solution u(x) = sin(pi * x) * exp(0.4 * x), u(0)=u(1)=0
    u_ex = np.sin(np.pi * x_glob) * np.exp(0.4 * x_glob)
    u_xx = np.exp(0.4 * x_glob) * ((0.16 - np.pi**2) * np.sin(np.pi * x_glob) + 0.8 * np.pi * np.cos(np.pi * x_glob))
    f_val = -u_xx + lam * u_ex

    b = np.zeros(n_glob)
    for e in range(E):
        idx = np.arange(e * N, (e + 1) * N + 1)
        b[idx] += M_loc @ f_val[idx]

    # Homogeneous Dirichlet BCs at nodes 0 and n_glob - 1
    u_num = np.zeros(n_glob)
    u_num[1:-1] = np.linalg.solve(A[1:-1, 1:-1], b[1:-1])
    return float(np.max(np.abs(u_num - u_ex))), n_glob

def run_sem_benchmark():
    err_p4, _ = solve_sem_helmholtz(E=2, N=4)
    err_p10, dofs = solve_sem_helmholtz(E=2, N=10)
    return {"err_N4": err_p4, "err_N10": err_p10, "total_dofs_N10": dofs, "spectral_gain_x": err_p4 / err_p10}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_sem_benchmark()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("MIT Patera GLL Spectral Element Benchmark:", res)
