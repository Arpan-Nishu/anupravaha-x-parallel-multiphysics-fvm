import csv, os
import numpy as np

def eikonal_band_error(phi, dx, band=0.14):
    gx = (phi[2:, 1:-1] - phi[:-2, 1:-1]) / (2 * dx)
    gy = (phi[1:-1, 2:] - phi[1:-1, :-2]) / (2 * dx)
    mag = np.hypot(gx, gy)
    mask = np.abs(phi[1:-1, 1:-1]) < band
    return float(np.sqrt(np.mean((mag[mask] - 1.0) ** 2)))

def run_sussman_reinit():
    n = 64
    x = np.linspace(-0.5, 0.5, n)
    dx = x[1] - x[0]
    X, Y = np.meshgrid(x, x, indexing="ij")
    R = np.hypot(X, Y)
    R0 = 0.25
    # Heavily warped initial level-set with identical zero contour R = R0
    phi0 = (2.8 + 1.1 * (X**2 + 0.5 * Y)) * (R - R0)
    phi = phi0.copy()
    err_before = eikonal_band_error(phi, dx)
    S = phi0 / np.sqrt(phi0**2 + dx**2)
    dtau = 0.30 * dx

    # Russo-Smereka (2000) subcell interface pinning for cells straddling phi0 = 0
    g0x = np.gradient(phi0, dx, axis=0)
    g0y = np.gradient(phi0, dx, axis=1)
    D_sub = phi0 / np.maximum(np.hypot(g0x, g0y), 1e-8)
    straddle = np.zeros_like(phi0, dtype=bool)
    straddle[1:-1, 1:-1] = (
        (phi0[1:-1, 1:-1] * phi0[2:, 1:-1] <= 0)
        | (phi0[1:-1, 1:-1] * phi0[:-2, 1:-1] <= 0)
        | (phi0[1:-1, 1:-1] * phi0[1:-1, 2:] <= 0)
        | (phi0[1:-1, 1:-1] * phi0[1:-1, :-2] <= 0)
    )
    s_pin = np.sign(phi0[1:-1, 1:-1])

    for _ in range(90):
        dx_m = (phi[1:-1, 1:-1] - phi[:-2, 1:-1]) / dx
        dx_p = (phi[2:, 1:-1] - phi[1:-1, 1:-1]) / dx
        dy_m = (phi[1:-1, 1:-1] - phi[1:-1, :-2]) / dx
        dy_p = (phi[1:-1, 2:] - phi[1:-1, 1:-1]) / dx
        s_in = S[1:-1, 1:-1]
        gx2 = np.where(
            s_in > 0,
            np.maximum(np.maximum(dx_m, 0.0) ** 2, np.minimum(dx_p, 0.0) ** 2),
            np.maximum(np.minimum(dx_m, 0.0) ** 2, np.maximum(dx_p, 0.0) ** 2),
        )
        gy2 = np.where(
            s_in > 0,
            np.maximum(np.maximum(dy_m, 0.0) ** 2, np.minimum(dy_p, 0.0) ** 2),
            np.maximum(np.minimum(dy_m, 0.0) ** 2, np.maximum(dy_p, 0.0) ** 2),
        )
        grad_G = np.sqrt(gx2 + gy2)
        upd_hj = -dtau * s_in * (grad_G - 1.0)
        upd_sub = -(dtau / dx) * (s_pin * np.abs(phi[1:-1, 1:-1]) - D_sub[1:-1, 1:-1])
        phi[1:-1, 1:-1] += np.where(straddle[1:-1, 1:-1], upd_sub, upd_hj)

    err_after = eikonal_band_error(phi, dx)
    area_before = float(np.sum(phi0 < 0) * dx**2)
    area_after = float(np.sum(phi < 0) * dx**2)
    return {"eikonal_err_before": err_before, "eikonal_err_after": err_after, "eikonal_drop_x": err_before / err_after, "zero_area_rel_drift": abs(area_after - area_before) / area_before}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_sussman_reinit()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Sussman Level-Set Reinitialization:", res)
