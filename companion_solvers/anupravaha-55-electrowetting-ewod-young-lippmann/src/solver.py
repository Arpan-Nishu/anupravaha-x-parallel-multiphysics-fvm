import csv, os
import numpy as np

def cap_base_radius(vol, theta):
    f = (np.pi / 3.0) * (2.0 + np.cos(theta)) * ((1.0 - np.cos(theta)) ** 2) / (np.sin(theta) ** 3)
    return (vol / f) ** (1.0 / 3.0)

def cap_volume(R, theta):
    return (np.pi * R**3 / 3.0) * (2.0 + np.cos(theta)) * ((1.0 - np.cos(theta)) ** 2) / (np.sin(theta) ** 3)

def run_ewod_benchmark():
    eps0, eps_d, d_ins, gamma = 8.854e-12, 3.15, 1.2e-6, 0.072
    theta0 = np.deg2rad(112.0)
    vol0 = 1.5e-9  # 1.5 uL droplet
    V_app = 68.0
    cos_v = np.clip(np.cos(theta0) + (eps0 * eps_d / (2.0 * d_ins * gamma)) * (V_app**2), -0.99, 0.99)
    theta_v = float(np.arccos(cos_v))
    r0 = cap_base_radius(vol0, theta0)
    rv = cap_base_radius(vol0, theta_v)
    vol_err = abs(cap_volume(rv, theta_v) - vol0) / vol0
    return {
        "theta0_deg": 112.0,
        "theta_actuated_deg": float(np.rad2deg(theta_v)),
        "radius_expansion_pct": float(100.0 * (rv - r0) / r0),
        "volume_rel_err": float(vol_err),
    }

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_ewod_benchmark()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("EWOD Young-Lippmann Actuation:", res)
