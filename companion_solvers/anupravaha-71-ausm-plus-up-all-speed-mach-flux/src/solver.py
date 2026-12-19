import csv, os
import numpy as np

GAMMA = 1.4

def m4_split(M, sign):
    if abs(M) >= 1.0:
        return 0.5 * (M + sign * abs(M))
    m2_pm = sign * 0.25 * ((M + sign * 1.0) ** 2)
    m2_mp = -sign * 0.25 * ((M - sign * 1.0) ** 2)
    return m2_pm * (1.0 - sign * 2.0 * m2_mp)

def p5_split(M, sign, alpha=3.0 / 16.0):
    if abs(M) >= 1.0:
        return 0.5 * (1.0 + sign * np.sign(M))
    m2_pm = sign * 0.25 * ((M + sign * 1.0) ** 2)
    m2_mp = -sign * 0.25 * ((M - sign * 1.0) ** 2)
    return m2_pm * ((sign * 2.0 - M) - sign * 16.0 * alpha * M * m2_mp)

def ausm_up_flux(rL, uL, pL, rR, uR, pR, M_inf=0.05):
    aL, aR = np.sqrt(GAMMA * pL / rL), np.sqrt(GAMMA * pR / rR)
    a12 = 0.5 * (aL + aR)
    r12 = 0.5 * (rL + rR)
    ML, MR = uL / a12, uR / a12
    M2_bar = 0.5 * (ML**2 + MR**2)
    M0 = np.sqrt(min(1.0, max(M2_bar, M_inf**2)))
    fa = M0 * (2.0 - M0)
    Kp, Ku = 0.25, 0.75
    Mp = -(Kp / fa) * max(1.0 - M2_bar, 0.0) * (pR - pL) / (r12 * a12**2)
    M12 = m4_split(ML, +1) + m4_split(MR, -1) + Mp
    mdot = a12 * M12 * (rL if M12 >= 0 else rR)
    alpha = (3.0 / 16.0) * (-4.0 + 5.0 * fa**2)
    pL5, pR5 = p5_split(ML, +1, alpha), p5_split(MR, -1, alpha)
    Pu = -Ku * pL5 * pR5 * (rL + rR) * fa * a12 * (uR - uL)
    p12 = pL5 * pL + pR5 * pR + Pu
    HL = GAMMA * pL / ((GAMMA - 1) * rL) + 0.5 * uL**2
    HR = GAMMA * pR / ((GAMMA - 1) * rR) + 0.5 * uR**2
    if mdot >= 0:
        return np.array([mdot, mdot * uL + p12, mdot * HL])
    return np.array([mdot, mdot * uR + p12, mdot * HR])

def run_ausm_all_speed_benchmark():
    # 1. Low-Mach pressure-jump sensitivity at u = 0, M_inf = 1e-3
    f_low = ausm_up_flux(1.2, 0.0, 101335.0, 1.2, 0.0, 101325.0, M_inf=1e-3)
    # 2. Supersonic Mach 2.4 pure upwind property: right state perturbation must not propagate upstream!
    f_sup1 = ausm_up_flux(1.2, 850.0, 1e5, 0.8, 700.0, 0.6e5, M_inf=2.4)
    f_sup2 = ausm_up_flux(1.2, 850.0, 1e5, 0.9, 680.0, 0.5e5, M_inf=2.4)
    sup_upwind_diff = float(np.linalg.norm(f_sup1 - f_sup2))
    return {"low_mach_mdot_response": float(f_low[0]), "supersonic_upstream_leakage": sup_upwind_diff}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_ausm_all_speed_benchmark()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Liou AUSM+-up All-Speed Flux:", res)
