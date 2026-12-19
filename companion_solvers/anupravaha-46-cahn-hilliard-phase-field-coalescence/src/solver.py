import csv, os
import numpy as np

def run_cahn_hilliard_coalescence():
    n = 48
    L = 1.0
    dx = L / n
    x = np.linspace(0, L, n, endpoint=False)
    X, Y = np.meshgrid(x, x, indexing="ij")
    eps = 0.032
    M = 0.02
    dt = 0.04

    # Two kissing circular droplets at (0.37, 0.50) and (0.63, 0.50) of radius R0 = 0.14
    r1 = np.hypot(X - 0.37, Y - 0.50)
    r2 = np.hypot(X - 0.63, Y - 0.50)
    phi = np.maximum(np.tanh((0.145 - r1) / (np.sqrt(2) * eps)), np.tanh((0.145 - r2) / (np.sqrt(2) * eps)))
    mass0 = float(np.mean(phi))

    kx = np.fft.fftfreq(n, d=dx) * 2.0 * np.pi
    KX, KY = np.meshgrid(kx, kx, indexing="ij")
    K2 = KX**2 + KY**2

    def free_energy(p):
        p_hat = np.fft.fft2(p)
        px = np.fft.ifft2(1j * KX * p_hat).real
        py = np.fft.ifft2(1j * KY * p_hat).real
        return float(np.sum(0.25 * (p**2 - 1.0) ** 2 + 0.5 * (eps**2) * (px**2 + py**2)) * (dx**2))

    energies = [free_energy(phi)]
    # Eyre convex-splitting spectral denominator: 1 + dt * M * (2 * K2 + eps^2 * K4)
    denom = 1.0 + dt * M * (2.0 * K2 + (eps**2) * (K2**2))

    for _ in range(90):
        nonlin = phi**3 - 3.0 * phi
        rhs_hat = np.fft.fft2(phi) - dt * M * K2 * np.fft.fft2(nonlin)
        phi = np.fft.ifft2(rhs_hat / denom).real
        energies.append(free_energy(phi))

    monotone_violations = sum(1 for k in range(len(energies) - 1) if energies[k + 1] > energies[k] + 1e-12)
    mass_err = abs(float(np.mean(phi)) - mass0)
    bridge_center_phi = float(phi[n // 2, n // 2])
    return {
        "energy_initial": energies[0],
        "energy_final": energies[-1],
        "monotone_violations": monotone_violations,
        "bridge_center_phi": bridge_center_phi,
        "mass_conservation_err": mass_err,
    }

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_cahn_hilliard_coalescence()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("Cahn-Hilliard Phase-Field Coalescence:", res)
