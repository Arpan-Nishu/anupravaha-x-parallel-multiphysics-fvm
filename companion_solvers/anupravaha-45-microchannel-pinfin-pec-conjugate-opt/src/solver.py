import csv, os
import numpy as np

def eval_pinfin_microchannel(dp_over_W, sL_over_dp, Re_dh=260.0):
    W, H, L = 400e-6, 600e-6, 0.020
    Dh = 2 * W * H / (W + H)
    kf, ks = 0.61, 205.0  # water + aluminum pin fins
    Pr = 6.2
    mu, rho, cp = 8.9e-4, 997.0, 4182.0
    u_in = Re_dh * mu / (rho * Dh)
    m_dot = rho * u_in * (W * H)

    # Plain fully developed rectangular microchannel (Shah & London aspect alpha = W/H = 0.667)
    Nu0 = 4.12
    f0 = 62.0 / Re_dh
    h0 = Nu0 * kf / Dh
    A0 = (W + 2 * H) * L
    Rth0 = 1.0 / (m_dot * cp) + 1.0 / (h0 * A0)

    dp = dp_over_W * W
    sL = sL_over_dp * dp
    n_pins = L / sL
    u_max = u_in / (1.0 - dp_over_W)
    Re_p = rho * u_max * dp / mu
    # Zukauskas laminar staggered tube/pin bank + endwall blending
    Nu_p = 0.90 * (Re_p**0.40) * (Pr**0.36)
    h_pin = Nu_p * kf / dp

    # Fin efficiency of cylindrical micro-pin of height H
    m_fin = np.sqrt(4.0 * h_pin / (ks * dp))
    eta_f = np.tanh(m_fin * H) / (m_fin * H)
    A_pins = n_pins * np.pi * dp * H
    A_base = A0 - 2.0 * n_pins * (0.25 * np.pi * dp**2)
    h_eff_area = h_pin * (A_base + eta_f * A_pins)
    Nu_equiv = (h_eff_area / A0) * Dh / kf

    # Gaddis-Gnielinski / Euler pin-drag + wall shear pressure drop -> equivalent friction factor f
    Eu_row = 1.45 * (Re_p ** (-0.25)) / ((1.0 - dp_over_W) ** 1.6)
    dP_pins = n_pins * Eu_row * 0.5 * rho * (u_max**2)
    dP_wall = f0 * (L / Dh) * 0.5 * rho * (u_in**2)
    f_equiv = (dP_pins + dP_wall) / ((L / Dh) * 0.5 * rho * (u_in**2))

    pec = (Nu_equiv / Nu0) / ((f_equiv / f0) ** (1.0 / 3.0))
    Rth = 1.0 / (m_dot * cp) + 1.0 / h_eff_area
    return float(pec), float(Rth), float(Rth0)

def run_pinfin_pec_optimization():
    best = None
    for b in np.linspace(0.18, 0.56, 39):
        for s in np.linspace(1.6, 4.2, 27):
            pec, rth, rth0 = eval_pinfin_microchannel(b, s)
            if best is None or pec > best[0]:
                best = (pec, float(b), float(s), rth, rth0)
    rth_drop = 100.0 * (best[4] - best[3]) / best[4]
    return {"max_PEC": best[0], "opt_dp_over_W": best[1], "opt_sL_over_dp": best[2], "Rth_reduction_pct": rth_drop}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_pinfin_pec_optimization()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("Microchannel Pin-Fin PEC Optimizer:", res)
