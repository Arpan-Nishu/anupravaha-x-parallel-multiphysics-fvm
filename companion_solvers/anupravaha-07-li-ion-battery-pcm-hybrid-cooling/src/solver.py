import csv, os
import numpy as np

def simulate_1d_radial_battery_pcm(nr=60, t_end=360.0, dt=1.0):
    r_cell, r_out = 0.0105, 0.0220
    r = np.linspace(0.0005, r_out, nr)
    dr = r[1] - r[0]
    is_cell = r <= r_cell
    q_gen = np.where(is_cell, 2.45e5, 0.0)
    T_amb, Ts, Tl = 298.15, 300.65, 302.15

    results = {}
    for mode, k_pcm, Lf_vol, h_ext in [
        ("DryAir", 0.65, 0.0, 12.0),
        ("PurePCM", 0.42, 1.70e8, 12.0),
        ("HybridPCMLiquid", 3.60, 0.91 * 1.70e8, 450.0),
    ]:
        T = np.full(nr, T_amb)
        k = np.where(is_cell, 2.80, k_pcm)
        rcp_base = np.where(is_cell, 2.20e6, 1.75e6)
        steps = int(t_end / dt)
        for _ in range(steps):
            in_mush = (~is_cell) & (T >= Ts) & (T <= Tl) & (Lf_vol > 0)
            rcp = rcp_base + np.where(in_mush, Lf_vol / (Tl - Ts), 0.0)
            # Implicit radial cylindrical FVM solve
            A = np.zeros((nr, nr))
            b = (rcp / dt) * T + q_gen
            for i in range(nr):
                A[i, i] = rcp[i] / dt
                if i > 0:
                    km = 2 * k[i] * k[i - 1] / (k[i] + k[i - 1])
                    rm = 0.5 * (r[i] + r[i - 1])
                    gm = (km * rm) / (r[i] * dr * dr)
                    A[i, i] += gm
                    A[i, i - 1] -= gm
                if i < nr - 1:
                    kp = 2 * k[i] * k[i + 1] / (k[i] + k[i + 1])
                    rp = 0.5 * (r[i] + r[i + 1])
                    gp = (kp * rp) / (r[i] * dr * dr)
                    A[i, i] += gp
                    A[i, i + 1] -= gp
                else:
                    ge = h_ext / dr
                    A[i, i] += ge
                    b[i] += ge * T_amb
            T = np.linalg.solve(A, b)
        fl = np.clip((T[~is_cell] - Ts) / (Tl - Ts), 0.0, 1.0)
        results[mode] = {"peak_K": float(T.max()), "melt_frac": float(fl.mean() if Lf_vol > 0 else 0.0)}
    return results

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = simulate_1d_radial_battery_pcm()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["mode", "peak_K", "melt_frac"])
        w.writeheader()
        for m, d in res.items():
            w.writerow({"mode": m, **d})
    print("Battery-PCM Radial FVM Benchmark:", res)
