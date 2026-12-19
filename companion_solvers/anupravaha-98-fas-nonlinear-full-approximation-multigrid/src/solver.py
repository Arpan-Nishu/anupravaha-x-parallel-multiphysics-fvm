import csv, os
import numpy as np

def nl_smooth(u, f, h, gamma, sweeps=3):
    u = u.copy()
    n = len(u) - 2
    for _ in range(sweeps):
        for i in range(1, n + 1):
            # Local scalar Newton step on (2*u_i - u_{i-1} - u_{i+1})/h^2 + gamma * u_i^4 = f_i
            res = (2.0 * u[i] - u[i - 1] - u[i + 1]) / (h**2) + gamma * (u[i] ** 4) - f[i]
            jac = 2.0 / (h**2) + 4.0 * gamma * (u[i] ** 3)
            u[i] -= res / jac
    return u

def nl_op(u, h, gamma):
    out = np.zeros_like(u)
    out[1:-1] = (2.0 * u[1:-1] - u[:-2] - u[2:]) / (h**2) + gamma * (u[1:-1] ** 4)
    return out

def restrict_fw(r_fine):
    # Full-weighting restriction from interior fine nodes 2, 4, ..., N_f-2
    return 0.25 * r_fine[1:-2:2] + 0.5 * r_fine[2:-1:2] + 0.25 * r_fine[3::2]

def prolong_lin(e_coarse):
    nf = 2 * (len(e_coarse) - 1) + 1
    ef = np.zeros(nf)
    ef[0::2] = e_coarse
    ef[1::2] = 0.5 * (e_coarse[:-1] + e_coarse[1:])
    return ef

def run_fas_nonlinear_multigrid():
    nf = 64  # intervals => 65 nodes (0..64)
    hf = 1.0 / nf
    hc = 2.0 * hf
    gamma = 6.0
    xf = np.linspace(0.0, 1.0, nf + 1)
    u_true = np.sin(np.pi * xf) + 0.5 * np.sin(2.0 * np.pi * xf)
    f_rhs = np.zeros_like(xf)
    f_rhs[1:-1] = (np.pi**2 * np.sin(np.pi * xf[1:-1]) + 2.0 * np.pi**2 * np.sin(2.0 * np.pi * xf[1:-1])) + gamma * (u_true[1:-1] ** 4)

    # 1. Single-grid nonlinear Gauss-Seidel (60 sweeps)
    u_sg = np.zeros_like(xf)
    u_sg = nl_smooth(u_sg, f_rhs, hf, gamma, sweeps=60)
    res_sg60 = float(np.linalg.norm((f_rhs - nl_op(u_sg, hf, gamma))[1:-1]))

    # 2. Brandt Two-Grid FAS V-cycles (16 cycles with exact coarse-grid nonlinear Newton solve)
    u_fas = np.zeros_like(xf)
    for _ in range(16):
        u_fas = nl_smooth(u_fas, f_rhs, hf, gamma, sweeps=3)
        rf = f_rhs - nl_op(u_fas, hf, gamma)
        u_restr = u_fas[0::2].copy()
        rc = np.zeros_like(u_restr)
        rc[1:-1] = restrict_fw(rf)
        f_H = nl_op(u_restr, hc, gamma) + rc
        u_H = u_restr.copy()
        nc_in = len(u_H) - 2
        for _ in range(6):
            res_c = (nl_op(u_H, hc, gamma) - f_H)[1:-1]
            J_c = np.diag(2.0 / hc**2 + 4.0 * gamma * (u_H[1:-1] ** 3)) - (1.0 / hc**2) * np.eye(nc_in, k=1) - (1.0 / hc**2) * np.eye(nc_in, k=-1)
            u_H[1:-1] -= np.linalg.solve(J_c, res_c)
        e_H = u_H - u_restr
        u_fas += prolong_lin(e_H)
        u_fas = nl_smooth(u_fas, f_rhs, hf, gamma, sweeps=3)

    res_fas12 = float(np.linalg.norm((f_rhs - nl_op(u_fas, hf, gamma))[1:-1]))
    sol_err = float(np.max(np.abs(u_fas - u_true)))
    return {"res_singlegrid_60": res_sg60, "res_fas_12cycles": res_fas12, "residual_gain_x": res_sg60 / max(res_fas12, 1e-16), "max_sol_err": sol_err}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_fas_nonlinear_multigrid()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Brandt Nonlinear FAS Multigrid:", res)
