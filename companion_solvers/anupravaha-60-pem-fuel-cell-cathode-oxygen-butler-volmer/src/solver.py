import csv, os
import numpy as np

def run_pemfc_gdl_solver():
    F, Rg, T = 96485.3, 8.314, 353.15
    eps, D0, delta = 0.68, 2.8e-5, 220e-6
    D_eff = (eps**1.5) * D0
    c_ch = 7.2  # mol/m^3 humidified air O2 at 2 atm
    j_lim = 4.0 * F * D_eff * c_ch / delta

    # FVM verification across GDL at j = 0.72 * j_lim
    nx = 40
    dx = delta / nx
    j_test = 0.72 * j_lim
    flux_O2 = j_test / (4.0 * F)
    A = np.zeros((nx, nx))
    b = np.zeros(nx)
    for i in range(nx):
        gw = D_eff / (0.5 * dx if i == 0 else dx)
        A[i, i] += gw
        if i == 0: b[i] += gw * c_ch
        else: A[i, i - 1] -= gw
        if i < nx - 1:
            ge = D_eff / dx
            A[i, i] += ge; A[i, i + 1] -= ge
        else:
            b[i] -= flux_O2
    c = np.linalg.solve(A, b)
    c_cl_fvm = c[-1] - 0.5 * dx * flux_O2 / D_eff
    c_cl_exact = c_ch * (1.0 - j_test / j_lim)

    # Sweep polarization curve
    js = np.linspace(200.0, 0.96 * j_lim, 120)
    E_rev, alpha_c, j0, R_ohm = 1.18, 0.5, 1.2, 0.8e-5
    V = E_rev - (Rg * T / (alpha_c * F)) * np.log(js / j0) - js * R_ohm + (Rg * T / (4.0 * F)) * np.log(1.0 - js / j_lim)
    P_W_cm2 = (js * np.maximum(V, 0.0)) / 1e4
    return {"j_lim_A_cm2": j_lim / 1e4, "max_power_W_cm2": float(P_W_cm2.max()), "gdl_conc_rel_err": abs(c_cl_fvm - c_cl_exact) / c_ch}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_pemfc_gdl_solver()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("PEMFC Cathode GDL & Polarization:", res)
