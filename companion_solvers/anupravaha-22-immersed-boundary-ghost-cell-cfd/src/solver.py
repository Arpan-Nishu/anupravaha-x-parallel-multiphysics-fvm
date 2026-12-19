import csv, os
import numpy as np

def run_ghost_cell_ibm_cylinder():
    n = 48
    x = np.linspace(-0.5, 0.5, n)
    dx = x[1] - x[0]
    X, Y = np.meshgrid(x, x, indexing="ij")
    R = np.hypot(X, Y)
    Ri, Ro = 0.18, 0.46

    def exact_T(r):
        return np.log(np.clip(r, Ri, Ro) / Ro) / np.log(Ri / Ro)

    fluid = (R > Ri) & (R < Ro)
    T = np.where(R <= Ri, 1.0, np.where(R >= Ro, 0.0, 0.5))

    # Identify inner ghost cells: inside Ri but with at least one fluid neighbor
    ghost_in = []
    for i in range(1, n - 1):
        for j in range(1, n - 1):
            if R[i, j] <= Ri:
                if fluid[i + 1, j] or fluid[i - 1, j] or fluid[i, j + 1] or fluid[i, j - 1]:
                    r_g = max(R[i, j], 1e-12)
                    n_hat = np.array([X[i, j] / r_g, Y[i, j] / r_g])
                    xb = Ri * n_hat
                    xip = 2.0 * xb - np.array([X[i, j], Y[i, j]])
                    ghost_in.append((i, j, xip[0], xip[1]))

    def bilinear(field, px, py):
        fi = np.clip((px - x[0]) / dx, 0, n - 1.001)
        fj = np.clip((py - x[0]) / dx, 0, n - 1.001)
        i0, j0 = int(fi), int(fj)
        tx, ty = fi - i0, fj - j0
        return (
            (1 - tx) * (1 - ty) * field[i0, j0]
            + tx * (1 - ty) * field[i0 + 1, j0]
            + (1 - tx) * ty * field[i0, j0 + 1]
            + tx * ty * field[i0 + 1, j0 + 1]
        )

    for _ in range(900):
        for i, j in zip(*np.where(R >= Ro)):
            T[i, j] = exact_T(R[i, j])
        for i, j, xip, yip in ghost_in:
            tip = bilinear(T, xip, yip)
            T[i, j] = 2.0 * 1.0 - tip
        T_new = T.copy()
        T_new[1:-1, 1:-1] = 0.25 * (T[2:, 1:-1] + T[:-2, 1:-1] + T[1:-1, 2:] + T[1:-1, :-2])
        T = np.where(fluid, 0.85 * T_new + 0.15 * T, T)

    T_ref = exact_T(R)
    l2_err = float(np.sqrt(np.mean((T[fluid] - T_ref[fluid]) ** 2)))
    return {"grid_n": n, "n_ghost_cells": len(ghost_in), "fluid_l2_err": l2_err}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_ghost_cell_ibm_cylinder()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("Ghost-Cell IBM Benchmark:", res)
