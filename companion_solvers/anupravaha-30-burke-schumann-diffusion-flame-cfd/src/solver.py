import csv, os
import numpy as np

def exact_burke_schumann(x_arr, y_val, xi=0.25, Pe=20.0):
    Z = np.full_like(x_arr, xi, dtype=float)
    for m in range(1, 80):
        Z += (2.0 / (m * np.pi)) * np.sin(m * np.pi * xi) * np.cos(m * np.pi * x_arr) * np.exp(-(m**2) * (np.pi**2) * y_val / Pe)
    return Z

def run_burke_schumann_flame():
    xi, Z_st, Pe = 0.25, 0.15, 20.0
    nx, ny = 80, 240
    dx = 1.0 / nx
    x = (np.arange(nx) + 0.5) * dx
    y_max = 1.2
    dy = y_max / ny

    Z = np.where(x <= xi, 1.0, 0.0)
    # Implicit Crank-Nicolson marching along streamwise y
    r = dy / (2.0 * Pe * dx**2)
    A = np.eye(nx) * (1.0 + 2.0 * r)
    B = np.eye(nx) * (1.0 - 2.0 * r)
    for i in range(nx):
        A[i, i] = 1.0 + (r if (i == 0 or i == nx - 1) else 2.0 * r)
        B[i, i] = 1.0 - (r if (i == 0 or i == nx - 1) else 2.0 * r)
        if i > 0:
            A[i, i - 1] = -r
            B[i, i - 1] = r
        if i < nx - 1:
            A[i, i + 1] = -r
            B[i, i + 1] = r

    y_hist, Z_center = [0.0], [float(Z[0])]
    for step in range(1, ny + 1):
        Z = np.linalg.solve(A, B @ Z)
        y_hist.append(step * dy)
        Z_center.append(float(Z[0]))

    y_hist = np.array(y_hist)
    Z_center = np.array(Z_center)
    Lf_fvm = float(np.interp(Z_st, Z_center[::-1], y_hist[::-1]))

    # Exact Fourier flame height at centerline x -> 0
    ys = np.linspace(0.01, y_max, 600)
    Zc_ex = np.array([exact_burke_schumann(np.array([0.0]), yv, xi, Pe)[0] for yv in ys])
    Lf_ex = float(np.interp(Z_st, Zc_ex[::-1], ys[::-1]))

    Z_mid_ex = exact_burke_schumann(x, y_max * 0.5, xi, Pe)
    # Re-evaluate FVM at y = 0.5 * y_max
    Z_half = np.where(x <= xi, 1.0, 0.0)
    for _ in range(ny // 2):
        Z_half = np.linalg.solve(A, B @ Z_half)
    l2_err = float(np.sqrt(np.mean((Z_half - Z_mid_ex) ** 2)))
    return {"flame_height_fvm": Lf_fvm, "flame_height_exact": Lf_ex, "height_rel_err": abs(Lf_fvm - Lf_ex) / Lf_ex, "midplane_l2_err": l2_err}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_burke_schumann_flame()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("Burke-Schumann Diffusion Flame:", res)
