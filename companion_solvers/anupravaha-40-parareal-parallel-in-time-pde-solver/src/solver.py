import csv, os
import numpy as np

def run_parareal_pde_benchmark():
    nx = 40
    dx = 1.0 / nx
    x = np.linspace(0, 1.0, nx, endpoint=False)
    nu, c_adv = 0.03, 0.6

    # Periodic advection-diffusion spatial operator L
    L = np.zeros((nx, nx))
    for i in range(nx):
        ip, im = (i + 1) % nx, (i - 1) % nx
        L[i, i] = -2.0 * nu / dx**2
        L[i, ip] = nu / dx**2 - c_adv / (2.0 * dx)
        L[i, im] = nu / dx**2 + c_adv / (2.0 * dx)

    P_slices = 16
    T_end = 0.48
    dT_slice = T_end / P_slices
    I = np.eye(nx)

    # Coarse propagator G: 1 Crank-Nicolson macro-step per slice (24x coarser than fine propagator F)
    G_mat = np.linalg.solve(I - 0.5 * dT_slice * L, I + 0.5 * dT_slice * L)
    def prop_G(u):
        return G_mat @ u

    # Fine propagator F: 24 Crank-Nicolson sub-steps per slice (evaluated in parallel across slices!)
    m_sub = 24
    dt_f = dT_slice / m_sub
    CN_step = np.linalg.solve(I - 0.5 * dt_f * L, I + 0.5 * dt_f * L)
    F_mat = np.linalg.matrix_power(CN_step, m_sub)
    def prop_F(u):
        return F_mat @ u

    u0 = np.sin(2.0 * np.pi * x) + 0.5 * np.cos(4.0 * np.pi * x)

    # Exact sequential fine trajectory
    U_fine_seq = [u0]
    for _ in range(P_slices):
        U_fine_seq.append(prop_F(U_fine_seq[-1]))
    U_fine_seq = np.array(U_fine_seq)

    # Parareal iteration k = 0 (coarse predictor)
    U_para = [u0]
    for _ in range(P_slices):
        U_para.append(prop_G(U_para[-1]))
    U_para = np.array(U_para)
    err_k0 = float(np.max(np.abs(U_para[-1] - U_fine_seq[-1])))

    K_iters = 4
    for _ in range(K_iters):
        # Parallel phase: evaluate F(U_n^k) and G(U_n^k) across all n = 0..P-1 simultaneously
        F_old = np.array([prop_F(U_para[n]) for n in range(P_slices)])
        G_old = np.array([prop_G(U_para[n]) for n in range(P_slices)])
        U_next = [u0]
        for n in range(P_slices):
            U_next.append(prop_G(U_next[-1]) + F_old[n] - G_old[n])
        U_para = np.array(U_next)

    err_k4 = float(np.max(np.abs(U_para[-1] - U_fine_seq[-1])))
    return {"p_slices": P_slices, "parareal_iters": K_iters, "err_coarse_k0": err_k0, "err_parareal_k4": err_k4, "theoretical_speedup_bound": P_slices / (K_iters + 0.5)}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_parareal_pde_benchmark()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("Parareal Parallel-in-Time Benchmark:", res)
