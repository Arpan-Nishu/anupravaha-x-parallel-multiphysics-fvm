import csv, os
import numpy as np

def run_hydro_turbine_runner_panel():
    # Lumped-vortex thin cambered hydrofoil panel solver (quarter-chord vortex, 3/4-chord tangency)
    M = 40
    c = 1.0
    f_camber = 0.04
    alpha = np.deg2rad(5.0)
    U_inf = 12.0  # m/s relative runner inflow

    x_edges = np.linspace(0.0, c, M + 1)
    z_camber = lambda x: 4.0 * f_camber * (x / c) * (1.0 - x / c)
    dz_dx = lambda x: 4.0 * (f_camber / c) * (1.0 - 2.0 * x / c)

    xv = 0.75 * x_edges[:-1] + 0.25 * x_edges[1:]
    xc = 0.25 * x_edges[:-1] + 0.75 * x_edges[1:]
    zv, zc = z_camber(xv), z_camber(xc)
    slopes = dz_dx(xc)
    normals = np.column_stack([-slopes, np.ones_like(slopes)])
    normals /= np.linalg.norm(normals, axis=1, keepdims=True)

    A = np.zeros((M, M))
    for i in range(M):
        for j in range(M):
            rx, rz = xc[i] - xv[j], zc[i] - zv[j]
            r2 = rx**2 + rz**2
            vel = np.array([rz, -rx]) / (2.0 * np.pi * r2)
            A[i, j] = np.dot(vel, normals[i])

    u_vec = U_inf * np.array([np.cos(alpha), np.sin(alpha)])
    rhs = -(normals @ u_vec)
    Gamma_panels = np.linalg.solve(A, rhs)
    Gamma_total = float(np.sum(Gamma_panels))
    cl_num = 2.0 * Gamma_total / (U_inf * c)
    cl_exact = 2.0 * np.pi * (alpha + 2.0 * f_camber / c)

    # Euler head for Francis runner cascade (pitch s_p = 0.65 m, U1 = 18 m/s, swirl-free draft tube V_u2 ~ 0)
    g = 9.81
    s_pitch = 0.65
    delta_Vu = Gamma_total / s_pitch
    H_euler = (18.0 * delta_Vu) / g

    return {
        "cl_panel": cl_num,
        "cl_thin_hydrofoil": float(cl_exact),
        "cl_rel_err": abs(cl_num - cl_exact) / cl_exact,
        "euler_runner_head_m": H_euler,
    }

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_hydro_turbine_runner_panel()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("Hydro-Turbine Runner Panel & Euler Solver:", res)
