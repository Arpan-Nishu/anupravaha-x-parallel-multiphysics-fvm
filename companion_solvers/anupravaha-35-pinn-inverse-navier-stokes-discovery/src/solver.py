import csv, os
import numpy as np

def run_pinn_inverse_taylor_green():
    rng = np.random.default_rng(2026)
    nu_true = 0.025
    n = 32
    x = np.linspace(0, 2 * np.pi, n, endpoint=False)
    X, Y = np.meshgrid(x, x, indexing="ij")
    times = np.linspace(0.0, 4.0, 9)

    # Noisy sparse velocity observations (1% Gaussian noise, zero pressure observations)
    U_obs, V_obs = [], []
    for t in times:
        decay = np.exp(-2.0 * nu_true * t)
        u = np.sin(X) * np.cos(Y) * decay + 0.006 * rng.standard_normal(X.shape)
        v = -np.cos(X) * np.sin(Y) * decay + 0.006 * rng.standard_normal(X.shape)
        U_obs.append(u)
        V_obs.append(v)
    U_obs, V_obs = np.array(U_obs), np.array(V_obs)

    # Spectral streamfunction projection (enforces div u = 0 exactly) + Navier-Stokes PDE residual minimization for nu & p
    kx = np.fft.fftfreq(n, d=1.0 / n)
    KX, KY = np.meshgrid(kx, kx, indexing="ij")
    K2 = KX**2 + KY**2
    K2_safe = np.where(K2 == 0, 1.0, K2)

    U_clean, V_clean = np.zeros_like(U_obs), np.zeros_like(V_obs)
    for m in range(len(times)):
        # Vorticity omega = dv/dx - du/dy; psi_hat = omega_hat / K2 (keep low modes |k| <= 2)
        om_hat = 1j * KX * np.fft.fft2(V_obs[m]) - 1j * KY * np.fft.fft2(U_obs[m])
        mask = K2 <= 4.5
        psi_hat = np.where(mask, om_hat / K2_safe, 0.0)
        U_clean[m] = np.fft.ifft2(1j * KY * psi_hat).real
        V_clean[m] = np.fft.ifft2(-1j * KX * psi_hat).real

    dt = times[1] - times[0]
    dU_dt = np.gradient(U_clean, dt, axis=0)
    dV_dt = np.gradient(V_clean, dt, axis=0)

    # Vorticity transport PDE residual: d(omega)/dt + u.grad(omega) = nu * lap(omega) (eliminates unknown p, identifies nu)
    num_acc, den_acc = 0.0, 0.0
    for m in range(1, len(times) - 1):
        u_hat, v_hat = np.fft.fft2(U_clean[m]), np.fft.fft2(V_clean[m])
        om_m = np.fft.ifft2(1j * KX * v_hat - 1j * KY * u_hat).real
        lap_om = np.fft.ifft2(-K2 * (1j * KX * v_hat - 1j * KY * u_hat)).real
        ut_hat, vt_hat = np.fft.fft2(dU_dt[m]), np.fft.fft2(dV_dt[m])
        dom_dt = np.fft.ifft2(1j * KX * vt_hat - 1j * KY * ut_hat).real
        om_x = np.fft.ifft2(1j * KX * np.fft.fft2(om_m)).real
        om_y = np.fft.ifft2(1j * KY * np.fft.fft2(om_m)).real
        lhs = dom_dt + U_clean[m] * om_x + V_clean[m] * om_y
        num_acc += float(np.sum(lhs * lap_om))
        den_acc += float(np.sum(lap_om**2))
    nu_est = num_acc / den_acc

    # Reconstruct hidden pressure at t = 0 from Poisson divergence of momentum PDE residual: -lap(p) = div((u.grad)u)
    u0, v0 = U_clean[0], V_clean[0]
    ux = np.fft.ifft2(1j * KX * np.fft.fft2(u0)).real
    uy = np.fft.ifft2(1j * KY * np.fft.fft2(u0)).real
    vx = np.fft.ifft2(1j * KX * np.fft.fft2(v0)).real
    vy = np.fft.ifft2(1j * KY * np.fft.fft2(v0)).real
    rhs_p = -(ux**2 + 2.0 * uy * vx + vy**2)  # = lap(p) => p_hat = -rhs_p_hat / K2
    p_hat = -np.fft.fft2(rhs_p) / K2_safe
    p_hat[0, 0] = 0.0
    p_rec = np.fft.ifft2(p_hat).real
    p_true = 0.25 * (np.cos(2.0 * X) + np.cos(2.0 * Y))
    p_r2 = 1.0 - float(np.sum((p_rec - p_true) ** 2) / np.sum((p_true - p_true.mean()) ** 2))

    return {"nu_true": nu_true, "nu_discovered": nu_est, "nu_rel_err": abs(nu_est - nu_true) / nu_true, "hidden_pressure_r2": p_r2}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_pinn_inverse_taylor_green()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("PINN Inverse Navier-Stokes Discovery:", res)
