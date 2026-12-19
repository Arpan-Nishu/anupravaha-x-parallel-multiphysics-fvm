import csv, os
import numpy as np

def solve_dg_p2(N, T_end=1.0):
    dx = 1.0 / N
    # 3-point Gauss-Legendre quadrature on [-1, 1] (exact up to degree 5)
    xi_q = np.array([-np.sqrt(3.0 / 5.0), 0.0, np.sqrt(3.0 / 5.0)])
    w_q = np.array([5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0])

    P = np.vstack([np.ones_like(xi_q), xi_q, 0.5 * (3.0 * xi_q**2 - 1.0)])  # (3, 3)
    dP = np.vstack([np.zeros_like(xi_q), np.ones_like(xi_q), 3.0 * xi_q])
    P_R = np.array([1.0, 1.0, 1.0])
    P_L = np.array([1.0, -1.0, 1.0])
    inv_M = np.array([0.5, 1.5, 2.5])  # (2k+1)/2

    xc = (np.arange(N) + 0.5) * dx
    # Project initial u0(x) = sin(2*pi*x) onto modal basis
    X_q = xc[:, None] + 0.5 * dx * xi_q[None, :]
    u0_q = np.sin(2.0 * np.pi * X_q)
    U = (u0_q * w_q[None, :]) @ P.T * inv_M[None, :]  # (N, 3)

    def rhs(U_state):
        u_q = U_state @ P  # (N, 3)
        vol = (u_q * w_q[None, :]) @ dP.T  # integral u * dP/dxi dxi
        u_right_minus = U_state @ P_R  # upwind flux for a = 1 > 0
        f_hat_R = u_right_minus
        f_hat_L = np.roll(u_right_minus, 1)
        surf = f_hat_R[:, None] * P_R[None, :] - f_hat_L[:, None] * P_L[None, :]
        return (2.0 / dx) * (vol - surf) * inv_M[None, :]

    dt = 0.08 * dx  # CFL <= 1/(2p+1) = 0.2 for P2 RKDG
    steps = int(np.ceil(T_end / dt))
    dt = T_end / steps
    for _ in range(steps):
        U1 = U + dt * rhs(U)
        U2 = 0.75 * U + 0.25 * (U1 + dt * rhs(U1))
        U = (1.0 / 3.0) * U + (2.0 / 3.0) * (U2 + dt * rhs(U2))

    u_num_q = U @ P
    u_ex_q = np.sin(2.0 * np.pi * (X_q - T_end))
    err2 = float(np.sum(((u_num_q - u_ex_q) ** 2) @ w_q) * (0.5 * dx))
    return np.sqrt(err2)

def run_dg_p2_convergence():
    e16 = solve_dg_p2(16)
    e32 = solve_dg_p2(32)
    e64 = solve_dg_p2(64)
    p = float(np.log2(e32 / e64))
    return {"err_16": e16, "err_32": e32, "err_64": e64, "order_p": p}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_dg_p2_convergence()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("MIT Cockburn-Shu DG-P2 Convergence:", res)
