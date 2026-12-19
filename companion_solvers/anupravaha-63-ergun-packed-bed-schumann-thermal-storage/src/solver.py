import csv, os
import numpy as np

def run_ergun_schumann_storage():
    L, eps, dp, us = 2.0, 0.38, 0.025, 0.45
    mu, rho_f, cp_f = 3.2e-5, 0.62, 1060.0
    rho_s, cp_s = 2600.0, 880.0
    hv = 1.4e4  # W/(m^3 K)

    dp_dx = 150.0 * mu * ((1 - eps) ** 2) * us / ((eps**3) * (dp**2)) + 1.75 * rho_f * (1 - eps) * (us**2) / ((eps**3) * dp)
    dP_total = dp_dx * L

    nx = 80
    dx = L / nx
    Tf = np.full(nx, 300.0)
    Ts = np.full(nx, 300.0)
    T_in = 650.0
    dt = 0.5
    cf_vol = eps * rho_f * cp_f
    cs_vol = (1.0 - eps) * rho_s * cp_s
    e_in_cum = 0.0

    for _ in range(300):
        # Semi-implicit upwind step conserving total fluid + solid energy exactly!
        # Eliminate Ts^{n+1}: Ts^{n+1} = (Ts^n + a_s * Tf^{n+1}) / (1 + a_s), where a_s = dt * hv / cs_vol
        a_s = dt * hv / cs_vol
        h_eff = hv / (1.0 + a_s)  # exact coupled sink: hv*(Tf^{n+1} - Ts^{n+1}) = h_eff * (Tf^{n+1} - Ts^n)
        adv = rho_f * cp_f * us / dx
        Tf_new = np.zeros(nx)
        for i in range(nx):
            t_up = T_in if i == 0 else Tf_new[i - 1]
            Tf_new[i] = (cf_vol * Tf[i] / dt + adv * t_up + h_eff * Ts[i]) / (cf_vol / dt + adv + h_eff)
        Ts_new = (Ts + a_s * Tf_new) / (1.0 + a_s)
        e_in_cum += dt * (rho_f * cp_f * us) * (T_in - Tf_new[-1])
        Tf, Ts = Tf_new, Ts_new

    e_stored = float(np.sum((cf_vol * (Tf - 300.0) + cs_vol * (Ts - 300.0)) * dx))
    ebal_err = abs(e_stored - e_in_cum) / e_in_cum
    return {"ergun_dP_Pa": float(dP_total), "stored_energy_MJ_m2": e_stored / 1e6, "energy_balance_rel_err": float(ebal_err), "Ts_inlet_K": float(Ts[0])}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_ergun_schumann_storage()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Ergun-Schumann Packed-Bed Storage:", res)
