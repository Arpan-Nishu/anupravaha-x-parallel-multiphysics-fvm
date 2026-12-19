import csv, os
import numpy as np

def re_cm(omega, ep, em, sp, sm):
    cep = ep - 1j * sp / omega
    cem = em - 1j * sm / omega
    return np.real((cep - cem) / (cep + 2.0 * cem))

def run_dep_crossover_benchmark():
    eps0 = 8.854187817e-12
    # High-permittivity / low-conductivity particle vs higher-conductivity medium (classic nDEP -> pDEP crossover)
    ep, em = 85.0 * eps0, 55.0 * eps0
    sp, sm = 0.005, 0.025
    num = (sm - sp) * (sp + 2.0 * sm)
    den = (ep - em) * (ep + 2.0 * em)
    omega_xo = np.sqrt(num / den)
    f_xo = float(omega_xo / (2.0 * np.pi))

    cm_at_xo = float(abs(re_cm(omega_xo, ep, em, sp, sm)))
    cm_low = float(re_cm(0.1 * omega_xo, ep, em, sp, sm))
    cm_high = float(re_cm(10.0 * omega_xo, ep, em, sp, sm))
    return {"crossover_freq_MHz": f_xo / 1e6, "abs_re_cm_at_xo": cm_at_xo, "re_cm_low_freq": cm_low, "re_cm_high_freq": cm_high}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_dep_crossover_benchmark()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Dielectrophoresis Clausius-Mossotti:", res)
