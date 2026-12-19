import csv, os
import numpy as np

trapz_fn = getattr(np, "trapezoid", np.trapz)

def evaluate_myring_auv_power(lam, nose_n, V_target=0.0045, U=1.5):
    rho, nu = 1025.0, 1.05e-6
    # Unit-D profile (D=1, L=lam): nose a=0.25L, mid b=0.45L, tail c=0.30L
    s = np.linspace(0.0, lam, 400)
    a, b_end = 0.25 * lam, 0.70 * lam
    c = 0.30 * lam
    theta = np.deg2rad(18.0)
    r = np.zeros_like(s)
    for k, x in enumerate(s):
        if x < a:
            r[k] = 0.5 * (1.0 - ((a - x) / a) ** 2) ** (1.0 / nose_n)
        elif x <= b_end:
            r[k] = 0.5
        else:
            xi = x - b_end
            r[k] = 0.5 - (1.5 / c**2 - np.tan(theta) / c) * xi**2 + (1.0 / c**3 - np.tan(theta) / c**2) * xi**3
            r[k] = max(r[k], 0.0)

    vol_unit = float(np.pi * trapz_fn(r**2, s))
    D = (V_target / vol_unit) ** (1.0 / 3.0)
    L = lam * D
    dr_ds = np.gradient(r, s)
    S_wet = float(2.0 * np.pi * (D**2) * trapz_fn(r * np.sqrt(1.0 + dr_ds**2), s))

    Re_L = U * L / nu
    Cf = 0.075 / ((np.log10(Re_L) - 2.0) ** 2)
    form_k = 1.0 + 1.5 * (lam ** (-1.5)) + 7.0 * (lam ** (-3.0))
    F_drag = 0.5 * rho * U**2 * S_wet * Cf * form_k
    P_watt = F_drag * U
    cd_vol = F_drag / (0.5 * rho * U**2 * (V_target ** (2.0 / 3.0)))
    return P_watt, cd_vol, L, D

def run_micro_auv_optimization():
    p_base, cd_base, _, _ = evaluate_myring_auv_power(lam=2.6, nose_n=1.4)
    best = None
    for lam in np.linspace(3.0, 9.5, 66):
        for n_exp in np.linspace(1.6, 3.2, 17):
            pw, cdv, L, D = evaluate_myring_auv_power(lam, n_exp)
            if best is None or pw < best[0]:
                best = (pw, cdv, float(lam), float(n_exp), float(L), float(D))
    red_pct = 100.0 * (p_base - best[0]) / p_base
    return {
        "power_baseline_W": p_base,
        "power_opt_W": best[0],
        "cd_vol_opt": best[1],
        "opt_L_over_D": best[2],
        "opt_nose_n": best[3],
        "power_reduction_pct": red_pct,
    }

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_micro_auv_optimization()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("Micro-AUV Myring Hull Optimization:", res)
