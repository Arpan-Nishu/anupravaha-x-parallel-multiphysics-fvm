import csv, os
import numpy as np

def run_buongiorno_nanofluid_fvm():
    ny = 100
    dy = 1.0 / ny
    yc = (np.arange(ny) + 0.5) * dy
    N_bt = 1.35  # D_T * dT / (D_B * T_m)
    phi_avg = 0.03
    phi = np.full(ny, phi_avg)
    # Implicit Backward-Euler conservative zero-flux FVM (t_end = 8.0 >> t_diff = 1.0)
    dt = 0.25
    A = np.eye(ny)
    for i in range(ny - 1):
        # Face flux J_{i+1/2} = -(phi_{i+1} - phi_i)/dy - N_bt * 0.5 * (phi_i + phi_{i+1})
        # Cell i gets +(dt/dy)*J_{i+1/2} on LHS; Cell i+1 gets -(dt/dy)*J_{i+1/2} on LHS
        c_i = (dt / dy) * (1.0 / dy - 0.5 * N_bt)
        c_ip1 = (dt / dy) * (-1.0 / dy - 0.5 * N_bt)
        A[i, i] += c_i
        A[i, i + 1] += c_ip1
        A[i + 1, i] -= c_i
        A[i + 1, i + 1] -= c_ip1
    for _ in range(35):
        phi = np.linalg.solve(A, phi)

    phi_ex = phi_avg * (N_bt * np.exp(-N_bt * yc)) / (1.0 - np.exp(-N_bt))
    l2_err = float(np.sqrt(np.mean((phi - phi_ex) ** 2)) / phi_avg)
    mass_err = abs(float(np.mean(phi)) - phi_avg) / phi_avg
    return {"N_bt": N_bt, "phi_cold_wall": float(phi[0]), "phi_hot_wall": float(phi[-1]), "profile_rel_l2": l2_err, "mass_rel_err": mass_err}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_buongiorno_nanofluid_fvm()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Buongiorno Nanofluid Stratification:", res)
