import csv, os
import numpy as np

def run_boiling_curve_benchmark():
    rho_l, rho_v = 958.4, 0.5977
    h_fg, sigma, g = 2.257e6, 0.0589, 9.81
    mu_l, cp_l, Pr_l = 2.82e-4, 4216.0, 1.75
    C_sf, n_exp = 0.013, 1.0

    dT = np.linspace(4.0, 22.0, 40)
    q_nb = mu_l * h_fg * np.sqrt(g * (rho_l - rho_v) / sigma) * ((cp_l * dT / (C_sf * h_fg * (Pr_l**n_exp))) ** 3)
    q_chf = 0.131 * rho_v * h_fg * ((sigma * g * (rho_l - rho_v) / (rho_v**2)) ** 0.25)
    slope = float(np.polyfit(np.log(dT), np.log(q_nb), 1)[0])
    dT_chf = float(np.interp(q_chf, q_nb, dT))
    return {"q_chf_MW_m2": float(q_chf / 1e6), "nucleate_log_slope": slope, "dT_at_chf_K": dT_chf}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_boiling_curve_benchmark()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Rohsenow-Zuber Boiling Curve:", res)
