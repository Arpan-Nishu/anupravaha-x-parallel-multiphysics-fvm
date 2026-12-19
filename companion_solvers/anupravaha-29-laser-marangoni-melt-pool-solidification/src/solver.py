import csv, os
import numpy as np

def solve_marangoni_cavity(sign_gamma):
    n = 28
    L = 1.0
    h = L / n
    x = (np.arange(n) + 0.5) * h
    X, Y = np.meshgrid(x, x, indexing="ij")
    # Streamfunction-vorticity + energy with Gaussian top laser flux and Marangoni top shear: omega_top = -(gamma_T/mu)*dT/dx
    T = np.zeros((n, n))
    psi = np.zeros((n, n))
    omega = np.zeros((n, n))
    q_laser = 2.4 * np.exp(-((x - 0.5) ** 2) / (0.16**2))
    Ma_coeff = 35.0 * sign_gamma

    for _ in range(320):
        # Update psi: -lap(psi) = omega
        for _ in range(8):
            psi[1:-1, 1:-1] = 0.25 * (psi[2:, 1:-1] + psi[:-2, 1:-1] + psi[1:-1, 2:] + psi[1:-1, :-2] + (h**2) * omega[1:-1, 1:-1])
        u = np.zeros_like(psi)
        v = np.zeros_like(psi)
        u[:, 1:-1] = (psi[:, 2:] - psi[:, :-2]) / (2.0 * h)
        v[1:-1, :] = -(psi[2:, :] - psi[:-2, :]) / (2.0 * h)

        # Top Marangoni shear at j = n-1: du/dy = Ma_coeff * dT/dx => omega_wall = -du/dy
        dT_dx_top = np.gradient(T[:, -1], h)
        omega_top = -Ma_coeff * dT_dx_top
        omega[:, -1] = 0.5 * omega[:, -1] + 0.5 * omega_top
        omega[1:-1, 1:-1] = 0.25 * (omega[2:, 1:-1] + omega[:-2, 1:-1] + omega[1:-1, 2:] + omega[1:-1, :-2])

        # Energy advection-diffusion + Gaussian top flux + cooled bottom/sides (T=0)
        T_new = T.copy()
        for i in range(1, n - 1):
            for j in range(1, n - 1):
                adv = u[i, j] * (T[i + 1, j] - T[i - 1, j]) / (2 * h) + v[i, j] * (T[i, j + 1] - T[i, j - 1]) / (2 * h)
                lap = (T[i + 1, j] + T[i - 1, j] + T[i, j + 1] + T[i, j - 1] - 4 * T[i, j]) / (h**2)
                T_new[i, j] = T[i, j] + 0.18 * (h**2) * (lap - adv)
        T_new[1:-1, -1] = T_new[1:-1, -2] + h * q_laser[1:-1]
        T_new[0, :] = 0.0
        T_new[-1, :] = 0.0
        T_new[:, 0] = 0.0
        T = T_new

    # Melt pool threshold T_melt = 0.22: measure half-width on top and depth at centerline i = n//2
    T_melt = 0.22
    width = float(np.sum(T[:, -1] >= T_melt) * h)
    ic = n // 2
    melted_y = x[T[ic, :] >= T_melt]
    depth = float(1.0 - melted_y.min()) if len(melted_y) else 0.0
    u_surf_right = float(u[int(0.68 * n), -2])
    return width, depth, u_surf_right

def run_laser_marangoni_benchmark():
    w_neg, d_neg, u_neg = solve_marangoni_cavity(sign_gamma=-1.0)
    w_pos, d_pos, u_pos = solve_marangoni_cavity(sign_gamma=+1.0)
    return {
        "width_gamma_neg": w_neg,
        "depth_gamma_neg": d_neg,
        "width_gamma_pos": w_pos,
        "depth_gamma_pos": d_pos,
        "u_surf_right_neg": u_neg,
        "u_surf_right_pos": u_pos,
    }

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_laser_marangoni_benchmark()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("Laser Marangoni Melt-Pool Benchmark:", res)
