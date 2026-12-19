import csv, os
import numpy as np
from numpy.polynomial.legendre import leggauss

def run_sn_dom_radiation():
    M = 8
    mu, w = leggauss(M)  # sum(w) = 2
    nx = 80
    tau_L = 2.0
    dtau = tau_L / nx
    Ib_left, Ib_right = 1.0, 0.0

    I = np.full((M, nx + 1), 0.5)
    for _ in range(180):
        # Cell-center mean intensity G_c = 0.5 * sum_m w_m * 0.5*(I_m,i + I_m,i+1)
        Ic = 0.5 * (I[:, :-1] + I[:, 1:])
        S_scat = 0.5 * (w @ Ic)  # isotropic conservative scattering source (omega_0 = 1)
        for m in range(M):
            if mu[m] > 0:
                I[m, 0] = Ib_left
                a = abs(mu[m]) / dtau
                for i in range(nx):
                    I[m, i + 1] = ((a - 0.5) * I[m, i] + S_scat[i]) / (a + 0.5)
            else:
                I[m, -1] = Ib_right
                a = abs(mu[m]) / dtau
                for i in range(nx - 1, -1, -1):
                    I[m, i] = ((a - 0.5) * I[m, i + 1] + S_scat[i]) / (a + 0.5)

    qr = (w * mu) @ I  # net radiative flux at every cell face 0..nx (normalized; for black walls J_L=1 => qr_incident = 0.5)
    flux_uniformity_err = float(np.max(np.abs(qr - qr.mean())) / abs(qr.mean()))
    # Analytical Heaslet-Warming / optically thick diffusion approximation 1 / (1 + 0.75 * tau_L) = 1 / 2.5 = 0.40 (normalized 2*qr)
    psi_num = float(2.0 * qr.mean())
    return {"optical_thickness": tau_L, "dimensionless_heat_flux_psi": psi_num, "flux_divergence_rel_err": flux_uniformity_err}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_sn_dom_radiation()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("S8 Discrete Ordinates Radiation:", res)
