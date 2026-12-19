import csv, os
import numpy as np

def simulate_droplet_evap(u_slip, d0=120e-6):
    rho_l, rho_g = 720.0, 1.05
    mu_g, D_ab = 1.95e-5, 1.4e-5
    Sc = mu_g / (rho_g * D_ab)
    BM = 0.65
    K_quiescent = (8.0 * rho_g * D_ab / rho_l) * np.log(1.0 + BM)

    d2 = d0**2
    dt = 1e-4
    t = 0.0
    hist_t, hist_d2 = [0.0], [d2]
    while d2 > 0.05 * (d0**2):
        dp = np.sqrt(d2)
        Re_p = rho_g * u_slip * dp / mu_g
        sh_half = 1.0 + 0.3 * (Re_p**0.5) * (Sc ** (1.0 / 3.0))
        d2 = max(0.0, d2 - dt * K_quiescent * sh_half)
        t += dt
        hist_t.append(t)
        hist_d2.append(d2)
    hist_t, hist_d2 = np.array(hist_t), np.array(hist_d2)
    slope, intercept = np.polyfit(hist_t, hist_d2, 1)
    pred = slope * hist_t + intercept
    r2 = 1.0 - float(np.sum((hist_d2 - pred) ** 2) / np.sum((hist_d2 - hist_d2.mean()) ** 2))
    return t, r2, abs(-slope - K_quiescent) / K_quiescent

def run_d2_law_benchmark():
    t_still, r2_still, k_err = simulate_droplet_evap(u_slip=0.0)
    t_conv, _, _ = simulate_droplet_evap(u_slip=6.0)
    accel_pct = 100.0 * (t_still - t_conv) / t_still
    return {"r2_quiescent_d2": r2_still, "k_evap_rel_err": k_err, "lifetime_still_s": t_still, "lifetime_conv_s": t_conv, "conv_accel_pct": accel_pct}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_d2_law_benchmark()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("Droplet d^2-Law Evaporation:", res)
