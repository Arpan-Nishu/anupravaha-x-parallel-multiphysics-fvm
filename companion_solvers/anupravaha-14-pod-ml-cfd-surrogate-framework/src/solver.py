import csv, os, time
import numpy as np

def run_pod_ml_cfd_surrogate_benchmark():
    rng = np.random.default_rng(2026)
    nx, ny = 32, 32
    x = np.linspace(0, 1, nx)
    y = np.linspace(0, 1, ny)
    X, Y = np.meshgrid(x, y)

    # Generate 48 parametric convective-thermal snapshots parameterized by (Ra_norm, Bi)
    params = rng.uniform([0.2, 0.5], [2.5, 4.0], size=(48, 2))
    snaps = []
    for ra_s, bi_s in params:
        # Smooth analytical + convective plume parametric field
        field = (
            (1.0 - X) / (1.0 + 0.15 * bi_s)
            + 0.22 * ra_s * np.sin(np.pi * X) * np.cos(np.pi * Y)
            + 0.06 * (ra_s**2) * np.sin(2 * np.pi * X) * np.sin(np.pi * Y)
        )
        snaps.append(field.ravel())
    snaps = np.array(snaps)  # (48, 1024)

    n_train = 36
    X_tr, X_te = params[:n_train], params[n_train:]
    S_tr, S_te = snaps[:n_train], snaps[n_train:]

    mean_f = S_tr.mean(axis=0)
    U, svals, Vt = np.linalg.svd(S_tr - mean_f, full_matrices=False)
    r = 5
    basis = Vt[:r]  # (r, 1024)
    energy_pct = 100.0 * float(np.sum(svals[:r] ** 2) / np.sum(svals**2))
    A_tr = (S_tr - mean_f) @ basis.T  # (n_train, r)

    # Standardized Gaussian Kernel Ridge Regression inside training fold only (zero leakage)
    mu_x = X_tr.mean(axis=0)
    sd_x = X_tr.std(axis=0) + 1e-12
    Z_tr = (X_tr - mu_x) / sd_x
    Z_te = (X_te - mu_x) / sd_x

    def rbf(A, B, gamma=0.45):
        d2 = np.sum((A[:, None, :] - B[None, :, :]) ** 2, axis=-1)
        return np.exp(-gamma * d2)

    K_tr = rbf(Z_tr, Z_tr)
    weights = np.linalg.solve(K_tr + 1e-8 * np.eye(n_train), A_tr)

    t0 = time.perf_counter()
    A_pred = rbf(Z_te, Z_tr) @ weights
    S_pred = mean_f + A_pred @ basis
    infer_us = (time.perf_counter() - t0) * 1e6 / len(X_te)

    ss_res = float(np.sum((S_te - S_pred) ** 2))
    ss_tot = float(np.sum((S_te - S_te.mean(axis=0)) ** 2))
    r2 = 1.0 - ss_res / ss_tot
    rel_l2 = float(np.linalg.norm(S_te - S_pred) / np.linalg.norm(S_te))
    return {
        "pod_modes": r,
        "captured_energy_pct": energy_pct,
        "test_r2": r2,
        "test_rel_l2": rel_l2,
        "inference_us_per_query": infer_us,
    }

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_pod_ml_cfd_surrogate_benchmark()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("POD-ML CFD Surrogate Benchmark:", res)
