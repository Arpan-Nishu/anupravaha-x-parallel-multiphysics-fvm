import csv, os
import numpy as np

def run_esp_diffuser_baffle_optimization():
    ny = 101
    y = np.linspace(-1.0, 1.0, ny)
    u_mean = 1.35  # m/s target ESP face velocity
    # Unbaffled wide-angle diffuser core jet profile (mass-flux normalized)
    raw_jet = 0.16 + 2.85 * np.exp(-4.2 * y**2)
    u_unbaffled = u_mean * raw_jet / np.mean(raw_jet)

    # Optimize graded perforated-screen loss profile K(y) = k0 + k1 * exp(-b * y^2) to satisfy ICAC EP-7 (CV < 0.15)
    dP_base = 1.6 * (u_mean**2)
    best_u = None
    best_cv = 1e9
    for k1 in np.linspace(2.0, 12.0, 41):
        for bw in np.linspace(2.5, 5.5, 16):
            K_baffle = 0.4 + k1 * np.exp(-bw * y**2)
            u_shape = np.sqrt((dP_base + u_unbaffled**2) / (1.0 + K_baffle))
            u_cand = u_mean * u_shape / np.mean(u_shape)
            cv_cand = float(np.std(u_cand) / np.mean(u_cand))
            if cv_cand < best_cv:
                best_cv = cv_cand
                best_u = u_cand
    u_baffled = best_u

    # Deutsch-Anderson local flux-weighted collection efficiency (SCA = 28 s/m, w_e = 0.145 m/s)
    w_e = 0.145
    A_plate_over_A = 28.0 * u_mean

    def metrics(u_prof):
        cv = float(np.std(u_prof) / np.mean(u_prof))
        penetration = float(np.sum(u_prof * np.exp(-w_e * A_plate_over_A / np.maximum(u_prof, 0.05))) / np.sum(u_prof))
        return cv, 1.0 - penetration

    cv_raw, eta_raw = metrics(u_unbaffled)
    cv_opt, eta_opt = metrics(u_baffled)
    emission_drop_pct = 100.0 * ((1.0 - eta_raw) - (1.0 - eta_opt)) / (1.0 - eta_raw)
    return {
        "cv_unbaffled": cv_raw,
        "cv_baffled": cv_opt,
        "eta_unbaffled": eta_raw,
        "eta_baffled": eta_opt,
        "ash_slip_reduction_pct": emission_drop_pct,
    }

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_esp_diffuser_baffle_optimization()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("Boiler-to-ESP Baffle Solver:", res)
