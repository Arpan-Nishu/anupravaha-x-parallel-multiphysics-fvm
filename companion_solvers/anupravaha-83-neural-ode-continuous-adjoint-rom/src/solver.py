import csv, os
import numpy as np

def run_neural_ode_adjoint_check():
    rng = np.random.default_rng(2026)
    d = 4
    W = 0.4 * rng.normal(size=(d, d))
    z0 = np.array([0.8, -0.5, 0.3, 0.6])
    z_target = np.array([0.2, 0.4, -0.1, 0.5])
    T_end, N_steps = 1.0, 600
    dt = T_end / N_steps

    def forward_traj(W_mat):
        traj = [z0.copy()]
        z = z0.copy()
        for _ in range(N_steps):
            f1 = W_mat @ np.tanh(z)
            f2 = W_mat @ np.tanh(z + 0.5 * dt * f1)
            f3 = W_mat @ np.tanh(z + 0.5 * dt * f2)
            f4 = W_mat @ np.tanh(z + dt * f3)
            z = z + (dt / 6.0) * (f1 + 2 * f2 + 2 * f3 + f4)
            traj.append(z.copy())
        loss = 0.5 * float(np.sum((z - z_target) ** 2))
        return loss, np.array(traj)

    loss0, Z = forward_traj(W)
    # Backward Pontryagin Adjoint ODE: da/dt = -J_z^T a, dL/dW = int_0^T a(t) tanh(z(t))^T dt
    a = Z[-1] - z_target
    grad_adj = np.zeros_like(W)
    for k in range(N_steps, 0, -1):
        zm = 0.5 * (Z[k] + Z[k - 1])
        sech2 = 1.0 - np.tanh(zm) ** 2
        Jz = W * sech2[None, :]  # df_i / dz_j = W_{ij} * sech^2(z_j)
        a_half = a + 0.5 * dt * (Jz.T @ a)
        grad_adj += dt * np.outer(a_half, np.tanh(zm))
        a = a + dt * (Jz.T @ a_half)

    # Central finite difference gradient verification across all 16 weights
    eps = 1e-6
    grad_fd = np.zeros_like(W)
    for i in range(d):
        for j in range(d):
            Wp = W.copy(); Wp[i, j] += eps
            Wm = W.copy(); Wm[i, j] -= eps
            grad_fd[i, j] = (forward_traj(Wp)[0] - forward_traj(Wm)[0]) / (2.0 * eps)

    rel_err = float(np.linalg.norm(grad_adj - grad_fd) / np.linalg.norm(grad_fd))
    return {"latent_dim": d, "loss": loss0, "adjoint_vs_fd_rel_err": rel_err}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_neural_ode_adjoint_check()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Neural-ODE Continuous Adjoint:", res)
