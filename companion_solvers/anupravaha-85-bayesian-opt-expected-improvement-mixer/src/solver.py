import csv, os, math
import numpy as np

def mixer_merit(X):
    # Multimodal 2D microfluidic chaotic-advection mixing figure-of-merit on [0, 1]^2
    x, y = X[:, 0], X[:, 1]
    return (
        0.88 * np.exp(-((x - 0.72) ** 2 + (y - 0.34) ** 2) / 0.045)
        + 0.62 * np.exp(-((x - 0.25) ** 2 + (y - 0.78) ** 2) / 0.06)
        + 0.08 * np.sin(3.0 * np.pi * x) * np.cos(2.0 * np.pi * y)
    )

def norm_pdf_cdf(z):
    pdf = np.exp(-0.5 * z**2) / np.sqrt(2.0 * np.pi)
    cdf = 0.5 * (1.0 + np.vectorize(math.erf)(z / math.sqrt(2.0)))
    return pdf, cdf

def run_gp_ei_mixer_opt():
    gx, gy = np.meshgrid(np.linspace(0, 1, 41), np.linspace(0, 1, 41))
    cand = np.column_stack([gx.ravel(), gy.ravel()])
    f_cand = mixer_merit(cand)
    true_opt = float(f_cand.max())

    # Symmetric 5-point space-filling initial DoE (4 quadrants + center) + 12 sequential GP-EI queries
    X_obs = np.array([[0.20, 0.20], [0.80, 0.20], [0.20, 0.80], [0.80, 0.80], [0.50, 0.50]])
    y_obs = mixer_merit(X_obs)
    init_best = float(y_obs.max())

    ell = 0.22
    for _ in range(14):
        y_mean = float(np.mean(y_obs))
        sf2 = max(float(np.var(y_obs)), 0.04)
        d2_oo = np.sum((X_obs[:, None, :] - X_obs[None, :, :]) ** 2, axis=-1)
        K = sf2 * np.exp(-d2_oo / (2 * ell**2)) + 1e-7 * np.eye(len(X_obs))
        d2_co = np.sum((cand[:, None, :] - X_obs[None, :, :]) ** 2, axis=-1)
        K_s = sf2 * np.exp(-d2_co / (2 * ell**2))
        K_inv_y = np.linalg.solve(K, y_obs - y_mean)
        mu = y_mean + K_s @ K_inv_y
        v = np.linalg.solve(K, K_s.T)
        var = np.maximum(sf2 - np.sum(K_s * v.T, axis=1), 1e-12)
        sig = np.sqrt(var)

        f_best = float(y_obs.max())
        Z = (mu - f_best - 0.01) / sig
        pdf, cdf = norm_pdf_cdf(Z)
        ei = (mu - f_best - 0.01) * cdf + sig * pdf
        nxt = cand[int(np.argmax(ei))]
        X_obs = np.vstack([X_obs, nxt])
        y_obs = np.append(y_obs, mixer_merit(nxt[None, :])[0])

    final_best = float(y_obs.max())
    return {"init_best": init_best, "final_best": final_best, "true_global_opt": true_opt, "optimality_ratio": final_best / true_opt}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_gp_ei_mixer_opt()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("GP-EI Bayesian Mixer Optimization:", res)
