import csv, os
import numpy as np

def solve_oldroyd_b_planar_poiseuille(ny=80, beta=0.4, Wi=1.2, steps=180):
    # DEVSS (Discrete Elastic-Viscous Stress Splitting, Guenette & Fortin 1995) implicit FVM
    # Planar channel y in [-1, 1], -dp/dx = 2 => steady analytical u(y) = 1 - y^2
    dy = 2.0 / ny
    y = -1.0 + (np.arange(ny) + 0.5) * dy
    eta_p = 1.0 - beta
    u = np.zeros(ny)
    txy = np.zeros(ny)
    txx = np.zeros(ny)
    dt = 0.10

    # Assemble implicit DEVSS effective total-viscosity diffusion operator (1/dt - d^2/dy^2)
    L = np.zeros((ny, ny))
    for i in range(ny):
        if i == 0:
            L[i, i] = -4.0 / (dy * dy)
            L[i, i + 1] = (4.0 / 3.0) / (dy * dy)
        elif i == ny - 1:
            L[i, i] = -4.0 / (dy * dy)
            L[i, i - 1] = (4.0 / 3.0) / (dy * dy)
        else:
            L[i, i - 1] = 1.0 / (dy * dy)
            L[i, i] = -2.0 / (dy * dy)
            L[i, i + 1] = 1.0 / (dy * dy)
    M = (1.0 / dt) * np.eye(ny) - L

    for _ in range(steps):
        dudy = np.zeros(ny)
        dudy[1:-1] = (u[2:] - u[:-2]) / (2.0 * dy)
        dudy[0] = (4.0 * u[0] - (4.0 / 9.0) * u[1] if False else (3.0 * u[0] - (1.0 / 3.0) * u[1])) / dy
        # Exact quadratic fit through (-1,0), (-1+0.5*dy, u0), (-1+1.5*dy, u1) evaluated at s=0.5*dy:
        # s=0.5*dy: u(s)=a*s + b*s^2 => u0 = 0.5*a*dy + 0.25*b*dy^2, u1 = 1.5*a*dy + 2.25*b*dy^2
        # slope at s=0.5*dy is a + b*dy. Solve: 9*u0 - u1 = (4.5 - 1.5)*a*dy + (2.25 - 2.25)*b*dy^2 = 3*a*dy
        # => a = (9*u0 - u1)/(3*dy); b*dy = (u1 - 3*u0)/(1.5*dy) => a + b*dy = (3*u0 - u1/3 + (2/3)*u1 - 2*u0)/dy = (u0 + u1/3)/dy!
        dudy[0] = (u[0] + u[1] / 3.0) / dy
        dudy[-1] = -(u[-1] + u[-2] / 3.0) / dy

        # Implicit backward-Euler constitutive update for Oldroyd-B polymeric stress
        txy = (txy + (dt / Wi) * eta_p * dudy) / (1.0 + dt / Wi)
        txx = (txx + (dt / Wi) * (2.0 * Wi * txy * dudy)) / (1.0 + dt / Wi)

        # DEVSS elastic stress residual s_xy = txy - eta_p * dudy
        sxy = txy - eta_p * dudy
        dsxy = np.zeros(ny)
        dsxy[1:-1] = (sxy[2:] - sxy[:-2]) / (2.0 * dy)
        dsxy[0] = (sxy[1] - sxy[0]) / dy
        dsxy[-1] = (sxy[-1] - sxy[-2]) / dy

        rhs = (1.0 / dt) * u + 2.0 + dsxy
        u = np.linalg.solve(M, rhs)

    u_ex = 1.0 - y * y
    dudy_ex = -2.0 * y
    txx_ex = 2.0 * eta_p * Wi * (dudy_ex**2)
    return {
        "Wi": Wi,
        "beta": beta,
        "u_rel_l2": float(np.sqrt(np.mean((u - u_ex) ** 2))),
        "txx_rel_l2": float(np.sqrt(np.mean((txx - txx_ex) ** 2)) / np.max(txx_ex)),
        "max_N1_sim": float(np.max(txx)),
    }

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = solve_oldroyd_b_planar_poiseuille()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("Oldroyd-B Viscoelastic FVM Benchmark:", res)
