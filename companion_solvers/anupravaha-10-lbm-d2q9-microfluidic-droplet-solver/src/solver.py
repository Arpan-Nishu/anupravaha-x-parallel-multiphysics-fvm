import csv, os
import numpy as np

def run_d2q9_shan_chen_droplet(n=48, r0=12.0, steps=320, G=-5.0):
    ex = np.array([0, 1, 0, -1, 0, 1, -1, -1, 1])
    ey = np.array([0, 0, 1, 0, -1, 1, 1, -1, -1])
    w = np.array([4 / 9, 1 / 9, 1 / 9, 1 / 9, 1 / 9, 1 / 36, 1 / 36, 1 / 36, 1 / 36])
    X, Y = np.meshgrid(np.arange(n), np.arange(n))
    rad = np.hypot(X - n / 2.0, Y - n / 2.0)
    rho = 0.16 + (1.93 - 0.16) * 0.5 * (1.0 - np.tanh((rad - r0) / 2.2))
    u = np.zeros((n, n))
    v = np.zeros((n, n))

    def feq(rho_f, ux, uy):
        f = np.zeros((9, n, n))
        u2 = ux * ux + uy * uy
        for i in range(9):
            eu = ex[i] * ux + ey[i] * uy
            f[i] = w[i] * rho_f * (1.0 + 3.0 * eu + 4.5 * eu * eu - 1.5 * u2)
        return f

    f = feq(rho, u, v)
    tau = 1.0
    for _ in range(steps):
        rho = np.sum(f, axis=0)
        ux = np.sum(f * ex[:, None, None], axis=0) / rho
        uy = np.sum(f * ey[:, None, None], axis=0) / rho
        psi = 1.0 - np.exp(-rho)
        Fx = np.zeros_like(rho)
        Fy = np.zeros_like(rho)
        for i in range(1, 9):
            psi_nb = np.roll(np.roll(psi, -int(ey[i]), axis=0), -int(ex[i]), axis=1)
            Fx += w[i] * psi_nb * ex[i]
            Fy += w[i] * psi_nb * ey[i]
        Fx *= -G * psi
        Fy *= -G * psi
        ux_eq = ux + tau * Fx / rho
        uy_eq = uy + tau * Fy / rho
        f = f - (1.0 / tau) * (f - feq(rho, ux_eq, uy_eq))
        for i in range(1, 9):
            f[i] = np.roll(np.roll(f[i], int(ey[i]), axis=0), int(ex[i]), axis=1)

    psi = 1.0 - np.exp(-rho)
    p_eos = rho / 3.0 + (G / 6.0) * psi * psi
    p_in = float(np.mean(p_eos[rad < 0.4 * r0]))
    p_out = float(np.mean(p_eos[rad > 1.7 * r0]))
    return {
        "r0": r0,
        "rho_liquid": float(np.mean(rho[rad < 0.4 * r0])),
        "rho_vapor": float(np.mean(rho[rad > 1.7 * r0])),
        "delta_p": p_in - p_out,
        "sigma_est": (p_in - p_out) * r0,
    }

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    r1 = run_d2q9_shan_chen_droplet(48, 10.0, 320)
    r2 = run_d2q9_shan_chen_droplet(56, 14.0, 320)
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(r1.keys()))
        w.writeheader()
        w.writerow(r1)
        w.writerow(r2)
    print("Shan-Chen D2Q9 Young-Laplace LBM:", r1, r2)
