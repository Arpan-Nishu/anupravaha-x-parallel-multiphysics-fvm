import csv, os
import numpy as np

def run_sofc_channel_fvm():
    nx = 60
    L, W = 0.10, 0.01
    dx = L / nx
    F, Rg = 96485.3, 8.314
    n_tot_in = 1.2e-4  # mol/s total anode H2 + H2O flow
    n_H2 = np.zeros(nx + 1); n_H2O = np.zeros(nx + 1); T = np.zeros(nx + 1)
    n_H2[0], n_H2O[0], T[0] = 0.95 * n_tot_in, 0.05 * n_tot_in, 1023.15
    V_cell = 0.74
    R_asr = 0.32e-4  # Ohm m^2
    cp_flow = 0.085  # W/K heat capacity rate

    j_arr = np.zeros(nx)
    E_arr = np.zeros(nx)
    for i in range(nx):
        y_h2 = max(n_H2[i] / n_tot_in, 1e-4)
        y_h2o = max(n_H2O[i] / n_tot_in, 1e-4)
        E0 = 1.253 - 2.45e-4 * T[i]
        E_nernst = E0 + (Rg * T[i] / (2.0 * F)) * np.log(y_h2 * np.sqrt(0.21) / y_h2o)
        j = max(0.0, (E_nernst - V_cell) / R_asr)
        dn = min(n_H2[i] - 1e-7, W * dx * j / (2.0 * F))
        j = dn * 2.0 * F / (W * dx)
        n_H2[i + 1] = n_H2[i] - dn
        n_H2O[i + 1] = n_H2O[i] + dn
        q_gen = j * W * dx * (1.25 - V_cell)
        T[i + 1] = T[i] + q_gen / cp_flow
        j_arr[i], E_arr[i] = j, E_nernst

    molar_err = float(np.max(np.abs((n_H2 + n_H2O) - n_tot_in)) / n_tot_in)
    uf = float((n_H2[0] - n_H2[-1]) / n_H2[0])
    return {"fuel_utilization": uf, "T_rise_K": float(T[-1] - T[0]), "E_in_V": float(E_arr[0]), "E_out_V": float(E_arr[-1]), "molar_conservation_err": molar_err}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_sofc_channel_fvm()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("SOFC Nernst-Thermal Channel:", res)
