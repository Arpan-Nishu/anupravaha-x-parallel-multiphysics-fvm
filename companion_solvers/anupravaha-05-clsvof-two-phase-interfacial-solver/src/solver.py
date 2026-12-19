import csv, os
import numpy as np

def run_clsvof_curvature_and_vortex_reversal(n=64, radius=0.20):
    h = 1.0 / n
    xs = (np.arange(n) + 0.5) / n
    X, Y = np.meshgrid(xs, xs)
    xc, yc = 0.5, 0.5
    psi = np.hypot(X - xc, Y - yc) - radius  # Signed distance level-set
    eps = 1.5 * h
    alpha0 = 0.5 * (1.0 - np.tanh(psi / eps))

    # Central gradient + divergence of unit normal for curvature kappa = div(grad(psi)/|grad(psi)|)
    px = (psi[1:-1, 2:] - psi[1:-1, :-2]) / (2.0 * h)
    py = (psi[2:, 1:-1] - psi[:-2, 1:-1]) / (2.0 * h)
    mag = np.maximum(np.hypot(px, py), 1e-12)
    nx_f, ny_f = px / mag, py / mag
    kappa = (nx_f[1:-1, 2:] - nx_f[1:-1, :-2]) / (2.0 * h) + (
        ny_f[2:, 1:-1] - ny_f[:-2, 1:-1]
    ) / (2.0 * h)

    band = np.abs(psi[2:-2, 2:-2]) < 1.2 * h
    kappa_mean = float(np.mean(kappa[band]))
    kappa_exact = 1.0 / radius

    # Time-reversed Rider-Kothe (1998) single-vortex mass conservation check
    T_per = 0.4
    dt = 0.005
    steps = int(T_per / dt)
    alpha = alpha0.copy()
    u0 = np.sin(np.pi * X) ** 2 * np.sin(2.0 * np.pi * Y)
    v0 = -np.sin(np.pi * Y) ** 2 * np.sin(2.0 * np.pi * X)
    mass_init = float(np.sum(alpha0) * h * h)
    for s in range(steps):
        cos_fac = np.cos(np.pi * (s + 0.5) * dt / T_per)
        u, v = u0 * cos_fac, v0 * cos_fac
        # Conservative flux-form upwind advection
        fx = np.zeros((n, n + 1))
        fy = np.zeros((n + 1, n))
        uf = 0.5 * (u[:, :-1] + u[:, 1:])
        vf = 0.5 * (v[:-1, :] + v[1:, :])
        fx[:, 1:-1] = np.where(uf >= 0, uf * alpha[:, :-1], uf * alpha[:, 1:])
        fy[1:-1, :] = np.where(vf >= 0, vf * alpha[:-1, :], vf * alpha[1:, :])
        alpha = alpha - (dt / h) * ((fx[:, 1:] - fx[:, :-1]) + (fy[1:, :] - fy[:-1, :]))

    mass_final = float(np.sum(alpha) * h * h)
    return {
        "grid_n": n,
        "kappa_sim": kappa_mean,
        "kappa_exact": kappa_exact,
        "curvature_rel_err": abs(kappa_mean - kappa_exact) / kappa_exact,
        "mass_conservation_err": abs(mass_final - mass_init) / mass_init,
        "shape_l1_err": float(np.mean(np.abs(alpha - alpha0))),
    }

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_clsvof_curvature_and_vortex_reversal()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("CLSVOF Verification:", res)
