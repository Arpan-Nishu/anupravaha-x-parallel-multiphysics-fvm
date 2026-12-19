import csv, os
import numpy as np

def run_sindy_burgers_discovery():
    N = 128
    L = 2.0 * np.pi
    x = np.linspace(0, L, N, endpoint=False)
    kx = np.fft.fftfreq(N, d=L / (2.0 * np.pi * N))
    nu_true = 0.05

    # Generate high-accuracy spectral RK4 viscous Burgers snapshots: u_t + u u_x = nu u_xx
    u = np.sin(x) + 0.5 * np.cos(2.0 * x)
    dt = 0.002
    def rhs(s):
        sh = np.fft.fft(s)
        sx = np.fft.ifft(1j * kx * sh).real
        sxx = np.fft.ifft(-(kx**2) * sh).real
        return -s * sx + nu_true * sxx

    snaps = []
    for step in range(220):
        k1 = rhs(u); k2 = rhs(u + 0.5 * dt * k1); k3 = rhs(u + 0.5 * dt * k2); k4 = rhs(u + dt * k3)
        u = u + (dt / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
        if step >= 20:
            snaps.append(u.copy())
    U = np.array(snaps)  # (T, N)
    Ut = np.gradient(U, dt, axis=0)[2:-2]
    Um = U[2:-2]

    Uh = np.fft.fft(Um, axis=1)
    Ux = np.fft.ifft(1j * kx[None, :] * Uh, axis=1).real
    Uxx = np.fft.ifft(-(kx[None, :] ** 2) * Uh, axis=1).real
    Uxxx = np.fft.ifft(-1j * (kx[None, :] ** 3) * Uh, axis=1).real

    # 8-term candidate PDE library: [1, u, u^2, u_x, u*u_x, u_xx, u*u_xx, u_xxx]
    Theta = np.column_stack([
        np.ones(Um.size), Um.ravel(), (Um**2).ravel(), Ux.ravel(),
        (Um * Ux).ravel(), Uxx.ravel(), (Um * Uxx).ravel(), Uxxx.ravel(),
    ])
    y = Ut.ravel()

    # Sequential Thresholded Least-Squares (STLSQ)
    xi = np.linalg.lstsq(Theta, y, rcond=None)[0]
    thr = 0.015
    for _ in range(6):
        active = np.abs(xi) >= thr
        xi_new = np.zeros_like(xi)
        xi_new[active] = np.linalg.lstsq(Theta[:, active], y, rcond=None)[0]
        xi = xi_new

    nnz = int(np.sum(np.abs(xi) > 0))
    c_adv_err = abs(xi[4] - (-1.0))
    c_visc_err = abs(xi[5] - nu_true) / nu_true
    return {"discovered_nnz": nnz, "coeff_u_ux": float(xi[4]), "coeff_uxx": float(xi[5]), "adv_abs_err": float(c_adv_err), "visc_rel_err": float(c_visc_err)}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_sindy_burgers_discovery()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("SINDy Sparse PDE Discovery:", res)
