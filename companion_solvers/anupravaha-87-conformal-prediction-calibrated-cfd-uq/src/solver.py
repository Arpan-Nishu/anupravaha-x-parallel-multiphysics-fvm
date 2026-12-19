import csv, os
import numpy as np

def run_conformal_cfd_uq():
    rng = np.random.default_rng(2026)
    # True Nusselt law Nu(Re) = 0.023 * Re^0.8 * Pr^0.4 + heteroscedastic skewed non-Gaussian model error
    def sample_data(n):
        Re = rng.uniform(4000.0, 50000.0, size=n)
        nu_base = 0.023 * (Re**0.8) * (4.5**0.4)
        scale = 0.04 * nu_base
        skew_noise = scale * (rng.exponential(1.0, size=n) - 1.0)
        return Re, nu_base + skew_noise, scale

    Re_tr, y_tr, _ = sample_data(200)
    Re_cal, y_cal, sig_cal = sample_data(400)
    Re_te, y_te, sig_te = sample_data(1000)

    # Fit log-linear power-law surrogate on training set
    c1, c0 = np.polyfit(np.log(Re_tr), np.log(np.maximum(y_tr, 1.0)), 1)
    pred = lambda r: np.exp(c0) * (r**c1)

    # Normalized nonconformity scores on calibration set at alpha = 0.10 (90% target coverage)
    alpha = 0.10
    scores = np.abs(y_cal - pred(Re_cal)) / sig_cal
    n_cal = len(scores)
    level = min(1.0, np.ceil((n_cal + 1) * (1.0 - alpha)) / n_cal)
    q_hat = float(np.quantile(scores, level, method="higher"))

    lo = pred(Re_te) - q_hat * sig_te
    hi = pred(Re_te) + q_hat * sig_te
    coverage = float(np.mean((y_te >= lo) & (y_te <= hi)))
    mean_width = float(np.mean(hi - lo))
    return {"target_coverage": 1.0 - alpha, "empirical_coverage": coverage, "q_hat": q_hat, "mean_interval_Nu": mean_width}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_conformal_cfd_uq()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Split-Conformal CFD Surrogate UQ:", res)
