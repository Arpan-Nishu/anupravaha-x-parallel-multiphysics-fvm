import csv, math, os
import numpy as np

def simulate_mfc_bioanode_channel(nx=80, ny=30):
    # 2D laminar channel [0, L=0.12 m] x [0, H=0.002 m]; electroactive biofilm on bottom wall y=0
    L, H = 0.12, 0.002
    dx, dy = L / nx, H / ny
    y = (np.arange(ny) + 0.5) * dy
    D_s = 1.1e-9     # m^2/s acetate diffusivity
    S_in = 5.0       # mol/m^3 inlet wastewater substrate
    Ks = 0.35        # mol/m^3 Monod half-saturation
    F, Rg, T = 96485.3, 8.31446, 303.15
    ne = 8.0         # 8 e- per mol acetate oxidized
    qmax_Xf_Lf = 3.2e-5  # mol/(m^2 s) max biofilm substrate consumption flux

    rows = []
    for u_mean in [0.0008, 0.0025, 0.0060]:  # m/s superficial flow speed
        # Parabolic Poiseuille velocity u(y) = 6 * u_mean * (y/H) * (1 - y/H)
        u_prof = 6.0 * u_mean * (y / H) * (1.0 - y / H)
        eta_a = 0.12  # V anode overpotential above E_KA
        nernst_fac = 1.0 / (1.0 + math.exp(-F * eta_a / (Rg * T)))

        S = np.full(ny, S_in)
        j_list = []
        for _ in range(nx):
            # Implicit marching in x: u_i (S_new - S_old)/dx = D_s * d^2 S_new / dy^2
            # Bottom boundary y=0: D_s * (S_0 - S_w)/(0.5*dy) = r_bio(S_w) (linearized around S[0])
            Sw = max(S[0], 1e-8)
            r_bio = qmax_Xf_Lf * (Sw / (Ks + Sw)) * nernst_fac
            k_eff_wall = r_bio / max(Sw, 1e-8)
            g_diff = D_s / (0.5 * dy)
            g_wall = (g_diff * k_eff_wall) / (g_diff + k_eff_wall)

            A = np.zeros((ny, ny))
            rhs = (u_prof / dx) * S
            for i in range(ny):
                A[i, i] = u_prof[i] / dx
                if i > 0:
                    c = D_s / (dy * dy)
                    A[i, i] += c
                    A[i, i - 1] -= c
                else:
                    A[i, i] += g_wall / dy
                if i < ny - 1:
                    c = D_s / (dy * dy)
                    A[i, i] += c
                    A[i, i + 1] -= c
                # Top wall y=H is insulated (zero flux)
            S = np.linalg.solve(A, rhs)
            flux_mol = g_wall * S[0]
            j_list.append(ne * F * flux_mol)

        flux_in = float(np.sum(u_prof * S_in * dy))
        flux_out = float(np.sum(u_prof * S * dy))
        cod_removal_pct = 100.0 * (flux_in - flux_out) / flux_in
        rows.append({
            "u_mean_m_s": u_mean,
            "avg_current_density_A_m2": float(np.mean(j_list)),
            "cod_removal_pct": cod_removal_pct,
        })
    return rows

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    rows = simulate_mfc_bioanode_channel()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print("Microbial Fuel Cell Biofilm Reactive CFD:", rows)
