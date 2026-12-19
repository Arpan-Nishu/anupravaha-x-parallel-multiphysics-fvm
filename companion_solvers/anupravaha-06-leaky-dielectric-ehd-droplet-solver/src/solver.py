import csv, os
import numpy as np

def evaluate_taylor_ehd_regime_map():
    rows = []
    for R, S, label in [(5.0, 2.0, "Prolate"), (2.0, 2.0, "Zero_Circulation"), (0.2, 2.0, "Oblate")]:
        lam = 1.0
        phi_T = R**2 + 1.0 - 2.0 * S + 0.6 * (R - S) * ((2.0 + 3.0 * lam) / (1.0 + lam))
        # Tangential surface velocity scale U_T ~ -(9 / (10 * (2 + R)^2 * (1 + lam))) * (R - S)
        u_surf = -0.9 * (R - S) / ((2.0 + R) ** 2 * (1.0 + lam))
        d_ca02 = (9.0 / 16.0) * (0.20 / (2.0 + R) ** 2) * phi_T
        rows.append({
            "regime": label,
            "R": R,
            "S": S,
            "phi_T": phi_T,
            "tangential_vel_theta45": u_surf,
            "deformation_Ca0p2": d_ca02,
        })
    return rows

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    rows = evaluate_taylor_ehd_regime_map()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print("Taylor EHD Regime Map:", rows)
