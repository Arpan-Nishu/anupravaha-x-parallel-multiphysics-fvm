import csv, os
import numpy as np

def run_turbulent_channel_retau395():
    Re_tau = 395.0
    nu = 1.0 / Re_tau
    u_tau = 1.0
    H = 1.0
    ny = 120
    # Hyperbolic-tangent wall-clustered faces on [0, H]
    xi = np.linspace(0.0, 1.0, ny + 1)
    gamma = 2.6
    yf = H * (1.0 - np.tanh(gamma * (1.0 - xi)) / np.tanh(gamma))
    yc = 0.5 * (yf[:-1] + yf[1:])
    dy = yf[1:] - yf[:-1]

    u = np.minimum(yc * Re_tau, (1.0 / 0.41) * np.log(np.maximum(yc * Re_tau, 1.0)) + 5.2)
    kappa, A_plus = 0.41, 26.0

    for _ in range(180):
        # Face velocity gradient and mixing-length eddy viscosity
        du_dy_f = np.zeros(ny + 1)
        du_dy_f[0] = u[0] / yc[0]
        du_dy_f[1:-1] = (u[1:] - u[:-1]) / (yc[1:] - yc[:-1])
        du_dy_f[-1] = 0.0  # symmetry centerline

        y_plus_f = yf * Re_tau
        lm = kappa * yf * (1.0 - np.exp(-y_plus_f / A_plus)) * np.sqrt(np.maximum(0.0, 1.0 - 0.85 * yf / H))
        nu_eff = nu + (lm**2) * np.abs(du_dy_f)

        # Tridiagonal FVM assembly: -(nu_eff_N*(u_{i+1}-u_i)/d_N - nu_eff_S*(u_i-u_{i-1})/d_S) = dy_i * u_tau^2 / H
        A = np.zeros((ny, ny))
        b = dy * (u_tau**2 / H)
        for i in range(ny):
            g_s = nu_eff[i] / (yc[i] - (0.0 if i == 0 else yc[i - 1]))
            A[i, i] += g_s
            if i > 0:
                A[i, i - 1] -= g_s
            if i < ny - 1:
                g_n = nu_eff[i + 1] / (yc[i + 1] - yc[i])
                A[i, i] += g_n
                A[i, i + 1] -= g_n
        u_new = np.linalg.solve(A, b)
        u = 0.6 * u_new + 0.4 * u

    y_plus = yc * Re_tau
    sub = y_plus < 4.0
    sub_err = float(np.max(np.abs(u[sub] - y_plus[sub]) / y_plus[sub]))
    log_reg = (y_plus >= 45.0) & (y_plus <= 240.0)
    u_log = (1.0 / 0.41) * np.log(y_plus[log_reg]) + 5.2
    log_err = float(np.mean(np.abs(u[log_reg] - u_log) / u_log))
    return {"re_tau": Re_tau, "sublayer_rel_err": sub_err, "loglaw_rel_err": log_err, "u_centerline_plus": float(u[-1])}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_turbulent_channel_retau395()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("Turbulent Channel Re_tau=395 FVM:", res)
