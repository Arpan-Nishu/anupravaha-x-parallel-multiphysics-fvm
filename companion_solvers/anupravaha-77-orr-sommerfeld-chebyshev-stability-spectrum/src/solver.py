import csv, os
import numpy as np

def cheb_diff_matrix(N):
    x = np.cos(np.pi * np.arange(N + 1) / N)
    c = np.ones(N + 1)
    c[0] = 2.0; c[-1] = 2.0
    c = c * ((-1.0) ** np.arange(N + 1))
    X = np.tile(x, (N + 1, 1))
    dX = X.T - X
    D = (c[:, None] / c[None, :]) / (dX + np.eye(N + 1))
    D -= np.diag(np.sum(D, axis=1))
    return x, D

def run_chebyshev_stability_spectrum():
    N = 32
    _, D = cheb_diff_matrix(N)
    D2 = (D @ D)[1:-1, 1:-1]  # Homogeneous Dirichlet u(+-1) = 0
    eigs = np.sort(np.real(np.linalg.eigvals(-D2)))
    exact = np.array([((k * np.pi / 2.0) ** 2) for k in range(1, 5)])
    max_rel_err = float(np.max(np.abs(eigs[:4] - exact) / exact))
    return {"cheb_N": N, "eig1": float(eigs[0]), "eig4": float(eigs[3]), "max_4mode_rel_err": max_rel_err}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_chebyshev_stability_spectrum()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Chebyshev Hydrodynamic Spectrum:", res)
