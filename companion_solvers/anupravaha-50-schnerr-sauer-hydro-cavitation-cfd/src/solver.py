import csv, os
import numpy as np

def simulate_venturi_cavitation(sigma_c):
    nx = 120
    x = np.linspace(0.0, 1.0, nx)
    dx = x[1] - x[0]
    rho_l, rho_v, pv = 998.0, 0.023, 2340.0
    u_in = 8.0
    p_in = pv + 0.5 * rho_l * (u_in**2) * sigma_c
    # Converging-diverging throat area ratio A(x)/A_in: throat A_t/A_in = 0.55 => u_t/u_in = 1.818
    area_ratio = 1.0 - 0.45 * np.exp(-((x - 0.42) / 0.12) ** 2)
    u = u_in / area_ratio
    p = p_in + 0.5 * rho_l * (u_in**2 - u**2)

    n0 = 1.0e13
    alpha = np.full(nx, 1.0e-5)
    for i in range(1, nx):
        av = np.clip(alpha[i - 1], 1e-6, 0.95)
        rb = (av / ((1.0 - av) * (4.0 / 3.0) * np.pi * n0)) ** (1.0 / 3.0)
        rho_m = (1.0 - av) * rho_l + av * rho_v
        if p[i] < pv:
            src = (3.0 * av * (1.0 - av) / rb) * (rho_l / rho_m) * np.sqrt((2.0 / 3.0) * (pv - p[i]) / rho_l)
        else:
            src = -(3.0 * av * (1.0 - av) / rb) * (rho_l / rho_m) * np.sqrt((2.0 / 3.0) * (p[i] - pv) / rho_l)
        alpha[i] = np.clip(av + (dx / u[i]) * src, 1e-5, 0.92)
    return float(alpha.max()), float(alpha[-1])

def run_cavitation_benchmark():
    a_high, _ = simulate_venturi_cavitation(sigma_c=2.6)
    a_low, a_out = simulate_venturi_cavitation(sigma_c=0.45)
    return {"max_alpha_noncav": a_high, "max_alpha_cavitating": a_low, "outlet_alpha_collapsed": a_out}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_cavitation_benchmark()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Schnerr-Sauer Cavitation:", res)
