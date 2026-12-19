import csv, os
import numpy as np

def run_lucas_washburn_benchmark():
    sigma, theta, rc = 0.072, np.deg2rad(25.0), 80e-6
    mu, rho, g = 8.9e-4, 997.0, 9.81
    p_cap = 2.0 * sigma * np.cos(theta) / rc
    h_eq = p_cap / (rho * g)

    # Early-time Washburn regime
    h = 1e-4
    dt = 1e-4
    ts, h2s = [], []
    for k in range(1, 200):
        dh_dt = (rc**2 / (8.0 * mu * h)) * (p_cap - rho * g * h)
        h += dt * dh_dt
        ts.append(k * dt)
        h2s.append(h**2)
    ts, h2s = np.array(ts), np.array(h2s)
    fit = np.polyval(np.polyfit(ts, h2s, 1), ts)
    r2_early = 1.0 - float(np.sum((h2s - fit) ** 2) / np.sum((h2s - h2s.mean()) ** 2))

    # Long-time hydrostatic equilibrium
    dt_long = 0.05
    for _ in range(4000):
        dh_dt = (rc**2 / (8.0 * mu * h)) * (p_cap - rho * g * h)
        h += dt_long * dh_dt
    return {"r2_early_washburn": r2_early, "h_equilibrium_m": float(h), "h_jurin_exact_m": float(h_eq), "eq_rel_err": abs(h - h_eq) / h_eq}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_lucas_washburn_benchmark()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Lucas-Washburn Capillary Rise:", res)
