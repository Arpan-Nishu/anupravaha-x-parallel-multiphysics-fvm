import csv, os
import numpy as np

def run_eki_thermal_assimilation():
    rng = np.random.default_rng(2026)
    nx = 40
    h = 1.0 / nx
    x = (np.arange(nx) + 0.5) * h
    # 1D FVM conduction-convection rod with 4 unknown zone heater strengths u in R^4
    A = np.zeros((nx, nx))
    for i in range(nx):
        A[i, i] = 2.0 / h**2 + 1.5
        if i > 0:
            A[i, i - 1] = -1.0 / h**2
        else:
            A[i, i] += 1.0 / h**2
        if i < nx - 1:
            A[i, i + 1] = -1.0 / h**2
        else:
            A[i, i] += 1.0 / h**2

    sensor_idx = np.linspace(3, nx - 4, 10, dtype=int)

    def forward_G(u_vec):
        q = np.zeros(nx)
        for z in range(4):
            q[z * 10 : (z + 1) * 10] = u_vec[z]
        T = np.linalg.solve(A, q)
        return T[sensor_idx]

    u_true = np.array([12.0, 28.0, 19.0, 34.0])
    sigma_obs = 0.004
    y_obs = forward_G(u_true) + sigma_obs * rng.standard_normal(len(sensor_idx))
    Gamma = (sigma_obs**2) * np.eye(len(sensor_idx))

    J = 48
    U_ens = rng.uniform(5.0, 40.0, size=(J, 4))
    err_init = float(np.linalg.norm(U_ens.mean(axis=0) - u_true) / np.linalg.norm(u_true))

    for _ in range(8):
        G_ens = np.array([forward_G(u) for u in U_ens])  # (J, M)
        u_mean = U_ens.mean(axis=0)
        g_mean = G_ens.mean(axis=0)
        dU = U_ens - u_mean
        dG = G_ens - g_mean
        C_ug = (dU.T @ dG) / (J - 1)
        C_gg = (dG.T @ dG) / (J - 1)
        K_gain = C_ug @ np.linalg.inv(C_gg + Gamma)
        noise = sigma_obs * rng.standard_normal(G_ens.shape)
        U_ens = U_ens + (y_obs[None, :] + noise - G_ens) @ K_gain.T

    u_post = U_ens.mean(axis=0)
    err_final = float(np.linalg.norm(u_post - u_true) / np.linalg.norm(u_true))
    return {"err_prior_rel": err_init, "err_posterior_rel": err_final, "error_drop_x": err_init / err_final}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_eki_thermal_assimilation()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("Ensemble Kalman Inversion CFD Assimilation:", res)
