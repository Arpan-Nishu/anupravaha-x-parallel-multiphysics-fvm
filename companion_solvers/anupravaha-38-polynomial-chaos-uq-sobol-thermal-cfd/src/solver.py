import csv, os
import numpy as np
from numpy.polynomial.legendre import leggauss, legval

def fin_tip_heat_flux(k_cond, h_conv):
    # Exact convective fin heat dissipation: Q = sqrt(h * P * k * A) * dT * tanh(m * L)
    P_perim, A_cs, L, dT = 0.08, 0.0004, 0.12, 55.0
    m = np.sqrt((h_conv * P_perim) / (k_cond * A_cs))
    return np.sqrt(h_conv * P_perim * k_cond * A_cs) * dT * np.tanh(m * L)

def run_pce_sobol_uq():
    # Uncertain conductivity k in [140, 220] W/(m K), uncertain h in [25, 85] W/(m^2 K)
    map_k = lambda xi1: 180.0 + 40.0 * xi1
    map_h = lambda xi2: 55.0 + 30.0 * xi2

    n_quad = 5
    pts, wts = leggauss(n_quad)  # integrates on [-1, 1] with weight 1; uniform density is 1/2 per dim
    p_deg = 3

    def eval_leg(n, x):
        c = np.zeros(n + 1)
        c[-1] = 1.0
        return legval(x, c)

    coeffs = {}
    for a1 in range(p_deg + 1):
        for a2 in range(p_deg + 1):
            if a1 + a2 <= p_deg:
                norm1 = 1.0 / (2 * a1 + 1)  # E[P_n^2] under Uniform[-1,1] = (1/2)*2/(2n+1) = 1/(2n+1)
                norm2 = 1.0 / (2 * a2 + 1)
                acc = 0.0
                for i in range(n_quad):
                    for j in range(n_quad):
                        q_val = fin_tip_heat_flux(map_k(pts[i]), map_h(pts[j]))
                        acc += 0.25 * wts[i] * wts[j] * q_val * eval_leg(a1, pts[i]) * eval_leg(a2, pts[j])
                coeffs[(a1, a2)] = (acc / (norm1 * norm2), norm1 * norm2)

    mean_pce = coeffs[(0, 0)][0]
    var_pce = sum((c**2) * nrm for idx, (c, nrm) in coeffs.items() if idx != (0, 0))
    var_k = sum((c**2) * nrm for (a1, a2), (c, nrm) in coeffs.items() if a1 > 0 and a2 == 0)
    var_h = sum((c**2) * nrm for (a1, a2), (c, nrm) in coeffs.items() if a2 > 0 and a1 == 0)
    sobol_k = var_k / var_pce
    sobol_h = var_h / var_pce

    rng = np.random.default_rng(2026)
    mc_xi = rng.uniform(-1.0, 1.0, size=(50000, 2))
    mc_q = fin_tip_heat_flux(map_k(mc_xi[:, 0]), map_h(mc_xi[:, 1]))
    std_err_rel = abs(np.sqrt(var_pce) - float(np.std(mc_q))) / float(np.std(mc_q))

    return {
        "mean_pce_W": float(mean_pce),
        "std_pce_W": float(np.sqrt(var_pce)),
        "std_vs_mc_rel_err": float(std_err_rel),
        "sobol_S_k": float(sobol_k),
        "sobol_S_h": float(sobol_h),
    }

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_pce_sobol_uq()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("Polynomial Chaos UQ & Sobol Sensitivity:", res)
