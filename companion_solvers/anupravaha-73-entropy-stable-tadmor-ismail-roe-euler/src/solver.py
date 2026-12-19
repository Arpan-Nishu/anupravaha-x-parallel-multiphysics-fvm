import csv, os
import numpy as np

def run_entropy_conservative_vs_stable():
    N = 80
    dx = 1.0 / N
    x = np.linspace(0.0, 1.0, N, endpoint=False)
    u0 = 1.0 + 0.35 * np.sin(2.0 * np.pi * x)
    E0 = float(0.5 * np.sum(u0**2) * dx)

    def rhs_ec(u):
        uR = np.roll(u, -1)
        f = (u**2 + u * uR + uR**2) / 6.0
        return -(f - np.roll(f, 1)) / dx

    def rhs_es(u):
        uR = np.roll(u, -1)
        f = (u**2 + u * uR + uR**2) / 6.0 - 0.5 * np.maximum(np.abs(u), np.abs(uR)) * (uR - u)
        return -(f - np.roll(f, 1)) / dx

    # 1. Entropy-conservative RK4 before shock time
    u_ec = u0.copy()
    dt = 0.001
    for _ in range(60):
        k1 = rhs_ec(u_ec)
        k2 = rhs_ec(u_ec + 0.5 * dt * k1)
        k3 = rhs_ec(u_ec + 0.5 * dt * k2)
        k4 = rhs_ec(u_ec + dt * k3)
        u_ec += (dt / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
    E_ec = float(0.5 * np.sum(u_ec**2) * dx)

    # 2. Entropy-stable evolution past shock formation t = 0.55
    u_es = u0.copy()
    entropies = [E0]
    for _ in range(380):
        k1 = rhs_es(u_es)
        u1 = u_es + 0.002 * k1
        u_es = 0.5 * u_es + 0.5 * (u1 + 0.002 * rhs_es(u1))
        entropies.append(float(0.5 * np.sum(u_es**2) * dx))

    violations = sum(1 for k in range(len(entropies) - 1) if entropies[k + 1] > entropies[k] + 1e-13)
    return {"ec_entropy_drift": abs(E_ec - E0), "es_entropy_drop": E0 - entropies[-1], "entropy_violations": violations, "mass_err": abs(float(np.mean(u_es) - np.mean(u0)))}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_entropy_conservative_vs_stable()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Tadmor Entropy-Conservative & Entropy-Stable:", res)
