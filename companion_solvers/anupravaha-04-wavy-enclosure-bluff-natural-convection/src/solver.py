import csv, os
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import factorized

def solve_differentially_heated_cavity(n=29, ra=1e4, pr=0.71, steps=900):
    h = 1.0 / (n - 1)
    # Interior Poisson solver for streamfunction nabla^2 psi = -omega
    ni = n - 2
    e = np.ones(ni)
    T1 = sparse.diags([e[:-1], -2 * e, e[:-1]], [-1, 0, 1], format="csc") / (h * h)
    I1 = sparse.eye(ni, format="csc")
    L = (sparse.kron(I1, T1) + sparse.kron(T1, I1)).tocsc()
    solve_psi = factorized(L)

    T = np.tile(1.0 - np.linspace(0.0, 1.0, n), (n, 1))
    omega = np.zeros((n, n))
    psi = np.zeros((n, n))
    dt = 0.18 * h * h / max(pr, 1.0)

    for _ in range(steps):
        # Wall Thom vorticity BCs
        omega[0, :] = -2.0 * psi[1, :] / (h * h)
        omega[-1, :] = -2.0 * psi[-2, :] / (h * h)
        omega[:, 0] = -2.0 * psi[:, 1] / (h * h)
        omega[:, -1] = -2.0 * psi[:, -2] / (h * h)

        u = np.zeros_like(psi)
        v = np.zeros_like(psi)
        u[1:-1, 1:-1] = (psi[2:, 1:-1] - psi[:-2, 1:-1]) / (2.0 * h)
        v[1:-1, 1:-1] = -(psi[1:-1, 2:] - psi[1:-1, :-2]) / (2.0 * h)

        dTdx = (T[1:-1, 2:] - T[1:-1, :-2]) / (2.0 * h)
        dTdy = (T[2:, 1:-1] - T[:-2, 1:-1]) / (2.0 * h)
        lapT = (T[1:-1, 2:] + T[1:-1, :-2] + T[2:, 1:-1] + T[:-2, 1:-1] - 4.0 * T[1:-1, 1:-1]) / (h * h)
        T[1:-1, 1:-1] += dt * (-(u[1:-1, 1:-1] * dTdx + v[1:-1, 1:-1] * dTdy) + lapT)
        T[:, 0] = 1.0
        T[:, -1] = 0.0
        T[0, :] = T[1, :]
        T[-1, :] = T[-2, :]

        dodx = (omega[1:-1, 2:] - omega[1:-1, :-2]) / (2.0 * h)
        dody = (omega[2:, 1:-1] - omega[:-2, 1:-1]) / (2.0 * h)
        lapO = (
            omega[1:-1, 2:] + omega[1:-1, :-2] + omega[2:, 1:-1] + omega[:-2, 1:-1] - 4.0 * omega[1:-1, 1:-1]
        ) / (h * h)
        omega[1:-1, 1:-1] += dt * (
            -(u[1:-1, 1:-1] * dodx + v[1:-1, 1:-1] * dody) + pr * lapO + ra * pr * dTdx
        )
        psi_in = solve_psi(-omega[1:-1, 1:-1].ravel())
        psi[1:-1, 1:-1] = psi_in.reshape((ni, ni))

    # 2nd-order one-sided hot-wall Nusselt number at x = 0
    dTdx_hot = (-3.0 * T[:, 0] + 4.0 * T[:, 1] - T[:, 2]) / (2.0 * h)
    trapz_fn = getattr(np, "trapezoid", getattr(np, "trapz", None))
    nu_avg = float(trapz_fn(-dTdx_hot, dx=h))
    return {"ra": ra, "nu_hot": nu_avg, "psi_max": float(np.max(np.abs(psi)))}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    r3 = solve_differentially_heated_cavity(29, 1e3, 0.71, 800)
    r4 = solve_differentially_heated_cavity(29, 1e4, 0.71, 1200)
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["ra", "nu_hot", "psi_max"])
        w.writeheader()
        w.writerow(r3)
        w.writerow(r4)
    print("Natural Convection Benchmark:", r3, r4)
