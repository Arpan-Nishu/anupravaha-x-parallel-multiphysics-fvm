import csv, os
import numpy as np

def simulate_coupled_mh_beds(UA_couple):
    Rg = 8.314
    P0 = 1.0e5
    # Paired two-alloy MH2024 system starting isothermally at ambient T0 = 305 K:
    # Bed 1 (High-pressure donor alloy, |dH1|=27.2 kJ/mol) -> Bed 2 (Low-pressure LaNi5 receiver, |dH2|=31.2 kJ/mol)
    # Adiabatically: Bed 1 cools (endothermic desorption) & Bed 2 heats (exothermic absorption) -> stalls early!
    # Thermally coupled (UA > 0): Bed 2's exothermic heat (T2 > T1) flows passively into Bed 1, sustaining H2 transfer!
    dH1, dS1 = 27200.0, 107.5
    dH2, dS2 = 31200.0, 108.0
    Ca, Ea = 42.0, 21170.0
    Cd, Ed = 12.0, 16450.0
    m_alloy = 1.0  # kg per bed
    cp_bed = 420.0  # J/(kg K)
    w_max = 0.014  # max H2 mass fraction (1.4 wt%)
    MW_H2 = 0.002016
    V_gas = 0.0018  # m^3 connecting manifold free volume

    w1, w2 = 0.0132, 0.0010
    T1, T2 = 305.0, 305.0
    P_line = 3.2e5
    n_gas0 = P_line * V_gas / (Rg * 305.0)
    m_total0 = m_alloy * (w1 + w2) + n_gas0 * MW_H2

    dt = 0.1
    for _ in range(3500):
        Peq1 = P0 * np.exp(-dH1 / (Rg * T1) + dS1 / Rg)
        Peq2 = P0 * np.exp(-dH2 / (Rg * T2) + dS2 / Rg)

        if P_line < Peq1 and w1 > 1e-5:
            dw1 = Cd * np.exp(-Ed / (Rg * T1)) * ((P_line - Peq1) / Peq1) * w1
        else:
            dw1 = 0.0
        if P_line > Peq2 and w2 < w_max:
            dw2 = Ca * np.exp(-Ea / (Rg * T2)) * np.log(P_line / Peq2) * (w_max - w2)
        else:
            dw2 = 0.0

        w1_new = np.clip(w1 + dt * dw1, 0.0, w_max)
        w2_new = np.clip(w2 + dt * dw2, 0.0, w_max)
        dm1 = m_alloy * (w1_new - w1)
        dm2 = m_alloy * (w2_new - w2)
        n_gas = max(1e-6, (m_total0 - m_alloy * (w1_new + w2_new)) / MW_H2)
        T_gas = 0.5 * (T1 + T2)
        P_line = n_gas * Rg * T_gas / V_gas

        q_rxn1 = (dm1 / dt) * (dH1 / MW_H2)
        q_rxn2 = (dm2 / dt) * (dH2 / MW_H2)
        q_c = UA_couple * (T2 - T1)
        T1 += dt * (q_rxn1 + q_c) / (m_alloy * cp_bed)
        T2 += dt * (q_rxn2 - q_c) / (m_alloy * cp_bed)
        w1, w2 = w1_new, w2_new

    m_total_end = m_alloy * (w1 + w2) + n_gas * MW_H2
    return float(w2 - 0.0010), abs(m_total_end - m_total0), float(T1), float(T2)

def run_coupled_mh_benchmark():
    gain_adiab, err1, _, _ = simulate_coupled_mh_beds(UA_couple=0.0)
    gain_coupled, err2, T1f, T2f = simulate_coupled_mh_beds(UA_couple=18.0)
    boost_pct = 100.0 * (gain_coupled - gain_adiab) / gain_adiab
    return {
        "h2_gain_adiabatic_wt": gain_adiab,
        "h2_gain_coupled_wt": gain_coupled,
        "transfer_boost_pct": boost_pct,
        "mass_conservation_err_kg": max(err1, err2),
    }

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_coupled_mh_benchmark()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("MH2024 Coupled Metal Hydride Beds:", res)
