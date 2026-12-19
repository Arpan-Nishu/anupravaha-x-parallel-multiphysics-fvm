import csv, math, os
import numpy as np

def simulate_vrfb_polarization_and_species_depletion():
    Rg, F, T = 8.31446, 96485.3, 300.0
    E0 = 1.255
    c_tot = 1500.0  # mol/m^3 (1.5 M vanadium)
    soc = 0.50
    a_spec = 1.6e4  # porous carbon felt specific area (m^2/m^3)
    L_elec = 0.004  # 4 mm electrode thickness
    i0 = 1.8        # A/m^2 exchange current density
    R_mem = 1.6e-4  # Ohm m^2 Nafion membrane area-specific resistance
    u_flow = 0.015  # m/s electrolyte superficial velocity
    H_chan = 0.10   # 10 cm channel height

    c2 = soc * c_tot
    c3 = (1.0 - soc) * c_tot
    cH = 3.5  # Proton activity in 3 M H2SO4 supporting electrolyte
    E_donnan = 0.055  # Nafion membrane Donnan potential offset (V)
    E_ocv = E0 + E_donnan + (Rg * T / F) * math.log((c2 * c2 * cH * cH) / (c3 * c3))

    curve = []
    for j_app in [200.0, 600.0, 1000.0, 1400.0, 1800.0]:  # A/m^2
        # Symmetric Butler-Volmer (alpha_a = alpha_c = 0.5): j = 2*i0*sinh(F*eta / (2*Rg*T))
        j_loc = j_app / (a_spec * L_elec)
        eta_act = (2.0 * Rg * T / F) * math.asinh(j_loc / (2.0 * i0))
        eta_ohm = j_app * R_mem
        # Streamwise reactant depletion delta_c along porous channel
        delta_c = (j_app * H_chan) / (F * u_flow * L_elec)
        eta_conc = -(2.0 * Rg * T / F) * math.log(max(1.0 - delta_c / c2, 0.05))
        v_cell = E_ocv - eta_act - eta_ohm - eta_conc
        curve.append({
            "current_density_A_m2": j_app,
            "E_ocv_V": E_ocv,
            "V_cell_V": v_cell,
            "power_density_W_m2": j_app * v_cell,
            "voltage_efficiency_pct": 100.0 * v_cell / E_ocv,
        })
    return curve

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    rows = simulate_vrfb_polarization_and_species_depletion()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print("VRFB Polarization Benchmark:", rows[-1])
