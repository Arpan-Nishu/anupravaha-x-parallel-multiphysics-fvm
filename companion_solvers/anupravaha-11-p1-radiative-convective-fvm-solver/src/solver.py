import csv, os
import numpy as np

def solve_p1_coupled_radiation_conduction(n=80, tau_L=2.0, N_stark=0.10):
    # 1D participating slab [0, 1] between black walls T_hot=1000 K, T_cold=500 K
    sigma = 5.670374419e-8
    Th, Tc, L = 1000.0, 500.0, 1.0
    kappa = tau_L / L
    k_cond = (4.0 * N_stark * sigma * (Th**3)) / kappa
    dx = L / n
    x = (np.arange(n) + 0.5) * dx

    # 1. Pure radiative equilibrium verification against exact P1 analytical flux 1/(1 + 3*tau_L/4)
    A_g = np.zeros((n, n))
    b_g = np.zeros(n)
    gamma_g = 1.0 / (3.0 * kappa)
    # Marshak black-wall conductance: q_w = 0.5 * (4*sigma*Tw^4 - G_w)
    g_cond = 2.0 * gamma_g / dx
    g_marshak = 0.5
    g_eff = (g_cond * g_marshak) / (g_cond + g_marshak)

    T = np.linspace(Th, Tc, n)
    for _ in range(35):
        A_g.fill(0.0)
        b_g = 4.0 * kappa * sigma * (T**4) * dx
        for i in range(n):
            A_g[i, i] = kappa * dx
            if i > 0:
                c = gamma_g / dx
                A_g[i, i] += c
                A_g[i, i - 1] -= c
            else:
                A_g[i, i] += g_eff
                b_g[i] += g_eff * 4.0 * sigma * (Th**4)
            if i < n - 1:
                c = gamma_g / dx
                A_g[i, i] += c
                A_g[i, i + 1] -= c
            else:
                A_g[i, i] += g_eff
                b_g[i] += g_eff * 4.0 * sigma * (Tc**4)
        G = np.linalg.solve(A_g, b_g)

        # Coupled conduction + radiative source -div(q_r) = kappa*(G - 4*sigma*T^4)
        A_t = np.zeros((n, n))
        b_t = kappa * (G - 4.0 * sigma * (T**4)) * dx
        for i in range(n):
            if i > 0:
                c = k_cond / dx
                A_t[i, i] += c
                A_t[i, i - 1] -= c
            else:
                c = 2.0 * k_cond / dx
                A_t[i, i] += c
                b_t[i] += c * Th
            if i < n - 1:
                c = k_cond / dx
                A_t[i, i] += c
                A_t[i, i + 1] -= c
            else:
                c = 2.0 * k_cond / dx
                A_t[i, i] += c
                b_t[i] += c * Tc
        T = 0.65 * T + 0.35 * np.linalg.solve(A_t, b_t)

    # Pure radiative equilibrium check (k_cond -> 0 => G_eq linear, psi_r = 1 / (1 + 0.75 * tau_L))
    A_eq = np.zeros((n, n))
    b_eq = np.zeros(n)
    for i in range(n):
        if i > 0:
            c = gamma_g / dx
            A_eq[i, i] += c
            A_eq[i, i - 1] -= c
        else:
            A_eq[i, i] += g_eff
            b_eq[i] += g_eff * 4.0 * sigma * (Th**4)
        if i < n - 1:
            c = gamma_g / dx
            A_eq[i, i] += c
            A_eq[i, i + 1] -= c
        else:
            A_eq[i, i] += g_eff
            b_eq[i] += g_eff * 4.0 * sigma * (Tc**4)
    G_eq = np.linalg.solve(A_eq, b_eq)
    qr_eq = g_eff * (4.0 * sigma * (Th**4) - G_eq[0])
    psi_sim = qr_eq / (sigma * (Th**4 - Tc**4))
    psi_exact = 1.0 / (1.0 + 0.75 * tau_L)
    return {
        "tau_L": tau_L,
        "psi_rad_eq_sim": float(psi_sim),
        "psi_rad_eq_exact": psi_exact,
        "rad_eq_rel_err": abs(float(psi_sim) - psi_exact) / psi_exact,
        "coupled_mid_T_K": float(T[n // 2]),
    }

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = solve_p1_coupled_radiation_conduction()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("P1 Radiation-Conduction FVM Benchmark:", res)
