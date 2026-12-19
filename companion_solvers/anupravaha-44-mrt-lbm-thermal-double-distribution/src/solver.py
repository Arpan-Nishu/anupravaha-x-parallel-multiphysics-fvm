import csv, os
import numpy as np

def run_mrt_thermal_couette_brinkman():
    ny = 25  # Wet-node walls at y = 0 and y = ny - 1 (exact height H = ny - 1 = 24)
    U_top = 0.08
    tau_v = 0.86
    nu = (tau_v - 0.5) / 3.0
    tau_T = 0.92
    alpha = (tau_T - 0.5) / 3.0  # D2Q5 c_s^2 = 1/3
    Pr = nu / alpha
    dT = 1.0

    # D2Q9 discrete velocities & Gram-Schmidt MRT matrix M (Lallemand & Luo 2000)
    ex = np.array([0, 1, 0, -1, 0, 1, -1, -1, 1], dtype=float)
    ey = np.array([0, 0, 1, 0, -1, 1, 1, -1, -1], dtype=float)
    M = np.array([
        [1, 1, 1, 1, 1, 1, 1, 1, 1],
        [-4, -1, -1, -1, -1, 2, 2, 2, 2],
        [4, -2, -2, -2, -2, 1, 1, 1, 1],
        [0, 1, 0, -1, 0, 1, -1, -1, 1],
        [0, -2, 0, 2, 0, 1, -1, -1, 1],
        [0, 0, 1, 0, -1, 1, 1, -1, -1],
        [0, 0, -2, 0, 2, 1, 1, -1, -1],
        [0, 1, -1, 1, -1, 0, 0, 0, 0],
        [0, 0, 0, 0, 0, 1, -1, 1, -1],
    ], dtype=float)
    M_inv = np.linalg.inv(M)
    s_nu = 1.0 / tau_v
    S = np.diag([0.0, 1.1, 1.2, 0.0, 1.2, 0.0, 1.2, s_nu, s_nu])
    MinvS = M_inv @ S

    w9 = np.array([4 / 9, 1 / 9, 1 / 9, 1 / 9, 1 / 9, 1 / 36, 1 / 36, 1 / 36, 1 / 36])
    opp9 = [0, 3, 4, 1, 2, 7, 8, 5, 6]

    def meq(rho, ux, uy):
        u2 = ux**2 + uy**2
        return np.column_stack([
            rho,
            rho * (-2.0 + 3.0 * u2),
            rho * (1.0 - 3.0 * u2),
            rho * ux,
            -rho * ux,
            rho * uy,
            -rho * uy,
            rho * (ux**2 - uy**2),
            rho * ux * uy,
        ])

    # Initialize D2Q9 distributions f(ny, 9)
    y_norm = np.arange(ny) / (ny - 1.0)
    f = np.outer(np.ones(ny), w9)
    # D2Q5 thermal distributions g(ny, 5): dirs 0:(0,0), 1:(1,0), 2:(0,1), 3:(-1,0), 4:(0,-1)
    w5 = np.array([1 / 3, 1 / 6, 1 / 6, 1 / 6, 1 / 6])
    ey5 = np.array([0, 0, 1, 0, -1])
    ex5 = np.array([0, 1, 0, -1, 0])
    g = np.outer(y_norm, w5)
    cp_eff = 0.00068  # Br = nu * U_top^2 / (alpha * cp_eff * dT) ~ 8.07 => T_max = (1 + Br/2)^2 / (2*Br) ~ 1.57
    Br = (nu * U_top**2) / (alpha * cp_eff * dT)

    def feq9(rho_v, ux_v, uy_v):
        eu = ux_v[:, None] * ex[None, :] + uy_v[:, None] * ey[None, :]
        u2 = (ux_v**2 + uy_v**2)[:, None]
        return rho_v[:, None] * w9[None, :] * (1.0 + 3.0 * eu + 4.5 * eu**2 - 1.5 * u2)

    for _ in range(5500):
        rho = f.sum(axis=1)
        ux = (f @ ex) / rho
        uy = (f @ ey) / rho
        m = f @ M.T
        f_col = f - (m - meq(rho, ux, uy)) @ MinvS.T

        f_next = f_col.copy()
        for k in range(9):
            if ey[k] == 1:
                f_next[1:, k] = f_col[:-1, k]
            elif ey[k] == -1:
                f_next[:-1, k] = f_col[1:, k]
        # Guo-Zheng-Shi (2002) wet-node non-equilibrium extrapolation on y=0 (u=0) and y=ny-1 (u=U_top)
        rho_in = f_next.sum(axis=1)
        ux_in = (f_next @ ex) / rho_in
        uy_in = (f_next @ ey) / rho_in
        feq_in = feq9(rho_in, ux_in, uy_in)
        f_next[0] = feq9(np.array([rho_in[1]]), np.array([0.0]), np.array([0.0]))[0] + (f_next[1] - feq_in[1])
        f_next[-1] = feq9(np.array([rho_in[-2]]), np.array([U_top]), np.array([0.0]))[0] + (f_next[-2] - feq_in[-2])
        f = f_next

        # D2Q5 thermal step with Guo source factor (1 - 0.5/tau_T) and non-equilibrium extrapolation BCs
        du_dy = np.gradient(ux, 1.0)
        q_visc = (nu * (du_dy**2)) / cp_eff
        T = g.sum(axis=1) + 0.5 * q_visc
        T[0], T[-1] = 0.0, 1.0
        geq = T[:, None] * w5[None, :] * (1.0 + 3.0 * (ux[:, None] * ex5[None, :] + uy[:, None] * ey5[None, :]))
        g_col = g - (1.0 / tau_T) * (g - geq) + (1.0 - 0.5 / tau_T) * w5[None, :] * q_visc[:, None]
        g_next = g_col.copy()
        g_next[1:, 2] = g_col[:-1, 2]
        g_next[:-1, 4] = g_col[1:, 4]
        T_nb1 = g_next[1].sum() + 0.5 * q_visc[1]
        T_nb2 = g_next[-2].sum() + 0.5 * q_visc[-2]
        geq_1 = T_nb1 * w5 * (1.0 + 3.0 * (ux[1] * ex5 + uy[1] * ey5))
        geq_m2 = T_nb2 * w5 * (1.0 + 3.0 * (ux[-2] * ex5 + uy[-2] * ey5))
        g_next[0] = 0.0 * w5 + (g_next[1] - geq_1)
        g_next[-1] = 1.0 * w5 * (1.0 + 3.0 * U_top * ex5) + (g_next[-2] - geq_m2)
        g = g_next

    ux = (f @ ex) / f.sum(axis=1)
    du_dy = np.gradient(ux, 1.0)
    T_num = g.sum(axis=1) + 0.5 * (nu * (du_dy**2)) / cp_eff
    T_num[0], T_num[-1] = 0.0, 1.0
    T_ex = y_norm + 0.5 * Br * y_norm * (1.0 - y_norm)
    u_ex = U_top * y_norm
    u_err = float(np.sqrt(np.mean((ux - u_ex) ** 2)) / U_top)
    t_err = float(np.sqrt(np.mean((T_num - T_ex) ** 2)))
    return {"brinkman_Br": float(Br), "prandtl": float(Pr), "u_rel_l2": u_err, "T_l2_err": t_err, "T_max_num": float(T_num.max())}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_mrt_thermal_couette_brinkman()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("MRT Thermal D2Q9-D2Q5 LBM Benchmark:", res)
