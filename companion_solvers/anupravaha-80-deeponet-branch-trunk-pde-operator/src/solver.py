import csv, os
import numpy as np

def run_deeponet_benchmark():
    rng = np.random.default_rng(2026)
    m_sensors = 40
    x = np.linspace(0.0, 1.0, m_sensors)
    dx = x[1] - x[0]
    nu, kap = 0.04, 1.5
    A = np.zeros((m_sensors, m_sensors))
    A[0, 0] = 1.0; A[-1, -1] = 1.0
    for i in range(1, m_sensors - 1):
        A[i, i] = 2.0 * nu / dx**2 + kap
        A[i, i - 1] = -nu / dx**2; A[i, i + 1] = -nu / dx**2

    n_samples = 160
    U_in = np.zeros((n_samples, m_sensors))
    S_out = np.zeros((n_samples, m_sensors))
    for s in range(n_samples):
        c = rng.normal(size=6)
        u = sum(c[k] * np.sin((k + 1) * np.pi * x) / (k + 1) for k in range(6))
        rhs = u.copy(); rhs[0] = 0.0; rhs[-1] = 0.0
        U_in[s] = u
        S_out[s] = np.linalg.solve(A, rhs)

    n_tr = 120
    # Trunk basis T(y): Chebyshev/Fourier spatial features; Branch net B(u) = U * W_branch -> bilinear B(u) @ T(y)^T
    p_rank = 12
    Trunk = np.column_stack([np.sin((k + 1) * np.pi * x) for k in range(p_rank)])  # (m, p)
    # Solve optimal Branch weight matrix W_B in min || U_tr @ W_B @ Trunk^T - S_tr ||_F^2
    # Project targets onto Trunk: C_tr = S_tr @ Trunk @ inv(Trunk^T Trunk)
    C_tr = S_out[:n_tr] @ np.linalg.pinv(Trunk.T)
    W_branch = np.linalg.lstsq(U_in[:n_tr], C_tr, rcond=None)[0]

    S_pred = (U_in[n_tr:] @ W_branch) @ Trunk.T
    S_te = S_out[n_tr:]
    r2 = 1.0 - float(np.sum((S_te - S_pred) ** 2) / np.sum((S_te - S_te.mean()) ** 2))
    rel_l2 = float(np.linalg.norm(S_te - S_pred) / np.linalg.norm(S_te))
    return {"latent_width_p": p_rank, "test_r2": r2, "test_rel_l2": rel_l2}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_deeponet_benchmark()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("DeepONet Branch-Trunk Operator:", res)
