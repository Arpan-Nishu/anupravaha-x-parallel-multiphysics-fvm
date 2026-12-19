import csv, os
import numpy as np

def run_ale_dgcl_benchmark():
    N = 40
    xi = np.linspace(0.0, 1.0, N + 1)
    u_inf = 1.2
    phi_dgcl = np.ones(N)
    phi_naive = np.ones(N)

    def mesh_faces(t):
        return xi + 0.14 * np.sin(2.0 * np.pi * xi) * np.sin(4.0 * np.pi * t)

    def mesh_vel_inst(t):
        return 0.14 * 4.0 * np.pi * np.sin(2.0 * np.pi * xi) * np.cos(4.0 * np.pi * t)

    dt = 0.035
    t = 0.0
    for _ in range(30):
        xf_n = mesh_faces(t)
        xf_np1 = mesh_faces(t + dt)
        Vn = xf_n[1:] - xf_n[:-1]
        Vnp1 = xf_np1[1:] - xf_np1[:-1]

        # 1. Exact swept-volume DGCL face velocity: w_dgcl = (xf^{n+1} - xf^n) / dt
        w_dgcl = (xf_np1 - xf_n) / dt
        flux_dgcl = u_inf - w_dgcl  # for uniform phi = 1
        phi_dgcl = (Vn * phi_dgcl - dt * (flux_dgcl[1:] - flux_dgcl[:-1])) / Vnp1

        # 2. Naive non-DGCL face velocity evaluated at t^n (violates V^{n+1}-V^n = dt * (w_R - w_L))
        w_naive = mesh_vel_inst(t)
        flux_naive = u_inf - w_naive
        phi_naive = (Vn * phi_naive - dt * (flux_naive[1:] - flux_naive[:-1])) / Vnp1
        t += dt

    err_dgcl = float(np.max(np.abs(phi_dgcl - 1.0)))
    err_naive = float(np.max(np.abs(phi_naive - 1.0)))
    return {"dgcl_freestream_err": err_dgcl, "naive_freestream_err": err_naive}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_ale_dgcl_benchmark()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("ALE Deforming-Mesh DGCL Benchmark:", res)
