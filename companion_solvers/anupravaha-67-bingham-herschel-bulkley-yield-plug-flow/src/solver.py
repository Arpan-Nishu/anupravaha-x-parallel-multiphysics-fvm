import csv, os
import numpy as np

def run_bingham_plug_fvm():
    mu_p, G, H = 1.0, 2.5, 1.0
    tau_y = 1.0  # exact unyielded plug half-width y0 = tau_y / G = 0.40
    y0 = tau_y / G
    m_reg = 800.0
    ny = 120
    dy = H / ny
    yc = (np.arange(ny) + 0.5) * dy
    u = 0.4 * (1.0 - yc**2)

    for _ in range(160):
        du_f = np.zeros(ny + 1)
        du_f[1:-1] = np.abs(u[1:] - u[:-1]) / dy
        du_f[-1] = np.abs(u[-1]) / (0.5 * dy)
        gd = np.maximum(du_f, 1e-10)
        mu_f = mu_p + tau_y * (1.0 - np.exp(-m_reg * gd)) / gd

        A = np.zeros((ny, ny))
        b = np.full(ny, G * dy)
        for i in range(ny):
            if i > 0:
                gs = mu_f[i] / dy; A[i, i] += gs; A[i, i - 1] -= gs
            gn = mu_f[i + 1] / (0.5 * dy if i == ny - 1 else dy)
            A[i, i] += gn
            if i < ny - 1: A[i, i + 1] -= gn
        u = 0.5 * np.linalg.solve(A, b) + 0.5 * u

    u_plug_ex = (G / (2.0 * mu_p)) * ((H - y0) ** 2)
    u_ex = np.where(yc <= y0, u_plug_ex, (G / (2.0 * mu_p)) * ((H - y0) ** 2 - (yc - y0) ** 2))
    rel_l2 = float(np.sqrt(np.mean((u - u_ex) ** 2)) / u_plug_ex)
    return {"plug_halfwidth_y0": y0, "u_plug_fvm": float(u[0]), "u_plug_exact": u_plug_ex, "rel_l2_err": rel_l2}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_bingham_plug_fvm()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Bingham Viscoplastic Plug Flow:", res)
