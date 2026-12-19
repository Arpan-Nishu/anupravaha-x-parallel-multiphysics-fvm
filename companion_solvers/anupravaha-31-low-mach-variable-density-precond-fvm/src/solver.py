import csv, os
import numpy as np

def run_low_mach_precond_benchmark():
    c = 340.0
    M = 1.0e-3
    u = M * c
    rho = 1.2

    # Unpreconditioned 1D 3-wave Euler Jacobian in primitive (p, u, s) variables: eigenvalues {u, u + c, u - c}
    J_raw = np.array([[u, rho * c**2, 0.0], [1.0 / rho, u, 0.0], [0.0, 0.0, u]])
    ev_raw = np.abs(np.linalg.eigvals(J_raw))
    cond_raw = float(ev_raw.max() / ev_raw.min())

    # Weiss-Smith / Turkel preconditioned 3-wave Jacobian scaling pressure time derivative by M_r^2 = M^2
    Mr2 = max(M**2, 1e-10)
    P_inv = np.diag([Mr2, 1.0, 1.0])
    J_pre = P_inv @ J_raw
    ev_pre = np.abs(np.linalg.eigvals(J_pre))
    cond_pre = float(ev_pre.max() / ev_pre.min())

    # Non-Boussinesq 1D variable-density heated duct (T_out = 2 * T_in => rho_out = 0.5 * rho_in => u_out = 2 * u_in)
    nx = 60
    x = np.linspace(0, 1, nx)
    T0, P0, Rg = 300.0, 101325.0, 287.05
    T = T0 * (1.0 + x)  # 300 K -> 600 K (non-Boussinesq Delta T / T0 = 1.0!)
    rho_x = P0 / (Rg * T)
    m_dot_in = rho_x[0] * u
    u_x = np.zeros(nx)
    u_x[0] = u
    for i in range(1, nx):
        u_x[i] = (rho_x[i - 1] * u_x[i - 1]) / rho_x[i]
    mass_flux_err = float(np.max(np.abs(rho_x * u_x - m_dot_in)) / m_dot_in)

    return {
        "mach": M,
        "cond_unpreconditioned": cond_raw,
        "cond_turkel_preconditioned": cond_pre,
        "stiffness_reduction_x": cond_raw / cond_pre,
        "non_boussinesq_mass_err": mass_flux_err,
    }

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_low_mach_precond_benchmark()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("Turkel Low-Mach Preconditioning:", res)
