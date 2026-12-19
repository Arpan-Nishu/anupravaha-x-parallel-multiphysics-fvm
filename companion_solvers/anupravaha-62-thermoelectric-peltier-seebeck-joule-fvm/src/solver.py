import csv, os
import numpy as np

def run_thermoelectric_fvm():
    S, rho_e, k = 210e-6, 1.0e-5, 1.55  # Bi2Te3 leg
    Z = (S**2) / (rho_e * k)
    L, A_cs = 1.5e-3, 1.0e-6
    Th = 300.0
    # At optimal current I_opt = S * Tc / R_e with adiabatic cold junction q_c = 0: Th - Tc = 0.5 * Z * Tc^2
    # Solve quadratic 0.5 * Z * Tc^2 + Tc - Th = 0
    Tc_exact = (-1.0 + np.sqrt(1.0 + 2.0 * Z * Th)) / Z
    Re = rho_e * L / A_cs
    I_opt = S * Tc_exact / Re
    Je = I_opt / A_cs

    # Solve Domenicali FVM: -k T'' = rho_e * Je^2, boundary at x=0: -k dT/dx|_{0} = -S * Tc * Je (adiabatic external load q_c=0 => Peltier absorbed equals conductive backflow into x>0: k dT/dx|_{0} = S * T(0) * Je), T(L) = Th
    nx = 80
    dx = L / nx
    M = np.zeros((nx, nx))
    b = np.full(nx, rho_e * (Je**2) * dx)
    for i in range(nx):
        if i == 0:
            # At x=0 face: conductive flux entering cell 0 from face 0 is -k*(T0 - T_face)/(0.5*dx), and boundary balance k*(T0 - T_face)/(0.5*dx) = S * T_face * Je
            # => T_face * (k/(0.5*dx) + S*Je) = (k/(0.5*dx))*T0 => flux out to cold end = S * Je * T_face = [ (S*Je * g0) / (g0 + S*Je) ] * T0
            g0 = k / (0.5 * dx)
            g_eff = (S * Je * g0) / (g0 + S * Je)
            M[i, i] += g_eff
        else:
            gw = k / dx
            M[i, i] += gw; M[i, i - 1] -= gw
        if i == nx - 1:
            ge = k / (0.5 * dx)
            M[i, i] += ge; b[i] += ge * Th
        else:
            ge = k / dx
            M[i, i] += ge; M[i, i + 1] -= ge
    T = np.linalg.solve(M, b)
    g0 = k / (0.5 * dx)
    Tc_fvm = float((g0 / (g0 + S * Je)) * T[0])
    dT_fvm = Th - Tc_fvm
    dT_exact = 0.5 * Z * (Tc_exact**2)
    return {"ZT_300K": float(Z * 300.0), "dT_max_fvm_K": dT_fvm, "dT_max_exact_K": float(dT_exact), "rel_err": abs(dT_fvm - dT_exact) / dT_exact}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_thermoelectric_fvm()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Thermoelectric Peltier-Seebeck FVM:", res)
