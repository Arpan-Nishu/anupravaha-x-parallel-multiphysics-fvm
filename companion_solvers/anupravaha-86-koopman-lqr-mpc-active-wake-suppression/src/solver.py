import csv, os
import numpy as np

def run_koopman_dmdc_lqr_wake():
    rng = np.random.default_rng(2026)
    # Unstable 2-mode vortex-shedding wake oscillator (spectral radius 1.04 > 1) + trailing-edge blowing actuator B
    th = 0.28
    A_true = 1.04 * np.array([[np.cos(th), -np.sin(th), 0.0], [np.sin(th), np.cos(th), 0.0], [0.05, 0.0, 0.92]])
    B_true = np.array([[0.45], [0.20], [0.30]])

    # 1. Collect 60 random-actuation training snapshots -> learn [A_hat, B_hat] via DMDc
    M = 60
    X_list, Y_list, U_list = [], [], []
    x = np.array([1.0, 0.0, 0.5])
    for _ in range(M):
        u = rng.uniform(-0.5, 0.5, size=(1,))
        xn = A_true @ x + B_true @ u
        X_list.append(x); U_list.append(u); Y_list.append(xn)
        x = xn * 0.95  # keep bounded during open-loop ID
    X_mat = np.column_stack(X_list)
    U_mat = np.column_stack(U_list)
    Y_mat = np.column_stack(Y_list)
    Omega = np.vstack([X_mat, U_mat])
    AB_hat = Y_mat @ np.linalg.pinv(Omega)
    A_hat, B_hat = AB_hat[:, :3], AB_hat[:, 3:]
    id_err = float(np.linalg.norm(A_hat - A_true) + np.linalg.norm(B_hat - B_true))

    # 2. Discrete Algebraic Riccati Equation (DARE) iteration for LQR gain K
    Q = np.eye(3)
    R = 0.25 * np.eye(1)
    P = Q.copy()
    for _ in range(120):
        P = Q + A_hat.T @ P @ A_hat - A_hat.T @ P @ B_hat @ np.linalg.inv(R + B_hat.T @ P @ B_hat) @ B_hat.T @ P @ A_hat
    K_lqr = np.linalg.inv(R + B_hat.T @ P @ B_hat) @ (B_hat.T @ P @ A_hat)

    # 3. Compare uncontrolled vs Koopman-LQR controlled wake energy after 45 steps
    x_open = np.array([1.0, 0.2, -0.3])
    x_ctrl = x_open.copy()
    for _ in range(45):
        x_open = A_true @ x_open
        u_k = -K_lqr @ x_ctrl
        x_ctrl = A_true @ x_ctrl + B_true @ u_k

    e_open = float(np.sum(x_open**2))
    e_ctrl = float(np.sum(x_ctrl**2))
    suppression_pct = 100.0 * (1.0 - e_ctrl / float(np.sum(np.array([1.0, 0.2, -0.3]) ** 2)))
    return {"dmdc_id_err": id_err, "open_loop_energy": e_open, "closed_loop_energy": e_ctrl, "wake_suppression_pct": suppression_pct}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_koopman_dmdc_lqr_wake()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Koopman-DMDc LQR Active Wake Control:", res)
