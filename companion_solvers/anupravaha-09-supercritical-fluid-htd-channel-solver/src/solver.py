import csv, math, os
import numpy as np

def sco2_props_8mpa(T):
    # Smooth analytical correlation of supercritical CO2 at P = 8.0 MPa around T_pc = 307.85 K
    Tpc = 307.85
    rho = 468.0 - 265.0 * math.tanh((T - Tpc) / 6.5)
    cp = 2400.0 + 29000.0 * math.exp(-((T - Tpc) / 4.2) ** 2)
    k = 0.052 - 0.024 * math.tanh((T - Tpc) / 7.5) + 0.022 * math.exp(-((T - Tpc) / 4.5) ** 2)
    mu = 3.4e-5 - 1.4e-5 * math.tanh((T - Tpc) / 7.0)
    return rho, cp, k, mu

def simulate_supercritical_channel_regimes():
    D = 0.010       # 10 mm vertical heated tube
    G = 850.0       # kg/(m^2 s) mass flux
    Tb = 301.0      # K bulk sub-pseudocritical inlet
    rho_b, cp_b, k_b, mu_b = sco2_props_8mpa(Tb)
    Re_b = G * D / mu_b
    Pr_b = mu_b * cp_b / k_b
    nu_db = 0.023 * (Re_b**0.8) * (Pr_b**0.4)

    rows = []
    for qw in [1.0e4, 3.8e4, 1.1e5, 2.2e5]:  # W/m^2 wall heat flux spanning sub-Tpc -> HTE peak -> HTD
        # Solve wall temperature Tw self-consistently with Jackson-Krasnoshchekov + buoyancy HTD
        Tw = Tb + 5.0
        for _ in range(40):
            ts = np.linspace(Tb, max(Tw, Tb + 0.1), 40)
            cp_avg = float(np.mean([sco2_props_8mpa(float(t))[1] for t in ts]))
            rho_w, _, _, _ = sco2_props_8mpa(Tw)
            n_exp = 0.4 if Tw <= 307.85 else max(0.15, 0.4 - 0.18 * ((Tw - 307.85) / 15.0))
            # Jackson-Hall upward-flow laminarization damping factor near Bo* ~ 6e-7
            gr_star = 9.81 * max(rho_b - rho_w, 0.0) * rho_b * (D**4) * qw / (k_b * (mu_b**2) * max(Tw - Tb, 0.5))
            bo_star = gr_star / ((Re_b**2.7) * (Pr_b**0.5))
            htd_factor = 1.0 - 0.52 * math.exp(-((math.log10(max(bo_star, 1e-12)) - (-6.15)) / 0.55) ** 2)
            nu = nu_db * ((rho_w / rho_b) ** 0.3) * ((cp_avg / cp_b) ** n_exp) * htd_factor
            h_tc = nu * k_b / D
            Tw = 0.6 * Tw + 0.4 * (Tb + qw / max(h_tc, 10.0))
        rows.append({
            "qw_W_m2": qw,
            "Tw_K": Tw,
            "h_W_m2K": qw / (Tw - Tb),
            "Bo_star": bo_star,
            "htd_factor": htd_factor,
        })
    return rows

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    rows = simulate_supercritical_channel_regimes()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print("Supercritical CO2 HTE/HTD Benchmark:", rows)
