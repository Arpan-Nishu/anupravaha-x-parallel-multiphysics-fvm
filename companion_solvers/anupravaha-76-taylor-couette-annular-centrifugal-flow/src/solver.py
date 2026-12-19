import csv, os
import numpy as np

def run_taylor_couette_fvm():
    R1, R2, Om1 = 0.5, 1.0, 4.0
    nr = 120
    dr = (R2 - R1) / nr
    rf = np.linspace(R1, R2, nr + 1)
    rc = 0.5 * (rf[:-1] + rf[1:])

    M = np.zeros((nr, nr))
    b = np.zeros(nr)
    u_in = Om1 * R1
    for i in range(nr):
        M[i, i] += dr / rc[i]  # u_theta / r^2 * r * dr = dr / r
        gw = rf[i] / (0.5 * dr if i == 0 else dr)
        M[i, i] += gw
        if i == 0: b[i] += gw * u_in
        else: M[i, i - 1] -= gw
        ge = rf[i + 1] / (0.5 * dr if i == nr - 1 else dr)
        M[i, i] += ge
        if i < nr - 1: M[i, i + 1] -= ge

    u = np.linalg.solve(M, b)
    A_c = -Om1 * (R1**2) / (R2**2 - R1**2)
    B_c = Om1 * (R1**2) * (R2**2) / (R2**2 - R1**2)
    u_ex = A_c * rc + B_c / rc
    rel_l2 = float(np.sqrt(np.mean((u - u_ex) ** 2)) / u_in)
    return {"nr": nr, "u_in": u_in, "rel_l2_err": rel_l2}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_taylor_couette_fvm()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Taylor-Couette Annular Swirl FVM:", res)
