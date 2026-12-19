import csv, os
import numpy as np

def wendland_grad(dx, dy, h):
    r = np.hypot(dx, dy)
    q = r / h
    mask = (q > 1e-12) & (q < 2.0)
    # dW/dr = (7/(4*pi*h^3)) * (-5 * q * (1 - q/2)^3)
    fac = np.zeros_like(r)
    fac[mask] = (7.0 / (4.0 * np.pi * h**3)) * (-5.0 * q[mask] * ((1.0 - 0.5 * q[mask]) ** 3)) / r[mask]
    return fac * dx, fac * dy

def run_wcsph_dam_break():
    dp = 0.05
    h = 1.3 * dp
    rho0 = 1000.0
    c0 = 18.0
    gamma = 7.0
    g = 9.81
    m_p = rho0 * (dp**2)

    xs, ys = np.meshgrid(np.arange(dp, 0.40, dp), np.arange(dp, 0.55, dp))
    pos = np.column_stack([xs.ravel(), ys.ravel()])
    N = len(pos)
    vel = np.zeros_like(pos)
    rho = np.full(N, rho0)
    x_front0 = float(pos[:, 0].max())
    total_mass0 = N * m_p

    dt = 0.0008
    for _ in range(180):
        dx = pos[:, 0:1] - pos[:, 0:1].T
        dy = pos[:, 1:2] - pos[:, 1:2].T
        gx, gy = wendland_grad(dx, dy, h)

        dvx = vel[:, 0:1] - vel[:, 0:1].T
        dvy = vel[:, 1:2] - vel[:, 1:2].T
        drho = m_p * np.sum(dvx * gx + dvy * gy, axis=1)
        rho = np.clip(rho + dt * drho, 0.96 * rho0, 1.08 * rho0)
        p = np.maximum(0.0, (rho0 * c0**2 / gamma) * ((rho / rho0) ** gamma - 1.0))

        # Monaghan viscosity + symmetric Tait pressure gradient
        vr = dvx * dx + dvy * dy
        r2 = dx**2 + dy**2 + 0.01 * h**2
        mu_ij = np.where(vr < 0.0, h * vr / r2, 0.0)
        Pi = -0.15 * c0 * mu_ij / (0.5 * (rho[:, None] + rho[None, :]))
        p_term = (p[:, None] / (rho[:, None] ** 2)) + (p[None, :] / (rho[None, :] ** 2)) + Pi

        ax = -m_p * np.sum(p_term * gx, axis=1)
        ay = -m_p * np.sum(p_term * gy, axis=1) - g
        vel[:, 0] += dt * ax
        vel[:, 1] += dt * ay
        pos += dt * vel

        # Reflective slip basin walls [dp/2, 1.2] x [dp/2, 1.0]
        for d_idx, lo, hi in [(0, 0.5 * dp, 1.2), (1, 0.5 * dp, 1.0)]:
            low_m = pos[:, d_idx] < lo
            pos[low_m, d_idx] = lo
            vel[low_m, d_idx] = np.maximum(0.0, -0.3 * vel[low_m, d_idx])
            hi_m = pos[:, d_idx] > hi
            pos[hi_m, d_idx] = hi
            vel[hi_m, d_idx] = np.minimum(0.0, -0.3 * vel[hi_m, d_idx])

    x_front_end = float(np.percentile(pos[:, 0], 98))
    cm_y_drop = float(ys.mean() - pos[:, 1].mean())
    return {
        "n_particles": N,
        "front_surge_gain_m": x_front_end - x_front0,
        "cm_y_drop_m": cm_y_drop,
        "mass_err": abs(len(pos) * m_p - total_mass0),
    }

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_wcsph_dam_break()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("WCSPH Dam-Break Free-Surface Benchmark:", res)
