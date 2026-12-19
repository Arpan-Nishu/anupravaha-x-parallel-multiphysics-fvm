import csv, os
import numpy as np

def sim_viv(Ur):
    fn, St, zeta, m_star = 1.0, 0.20, 0.015, 8.0
    CL0, eps, Aw = 0.35, 0.30, 12.0
    wn = 2.0 * np.pi * fn
    ws = 2.0 * np.pi * St * Ur * fn
    Y, Yd, q, qd = 0.01, 0.0, 0.1, 0.0
    dt = 0.005
    peaks = []
    for k in range(5000):
        Ydd = (CL0 * (Ur**2) * (fn**2) / (2.0 * np.pi * m_star)) * q - 2.0 * zeta * wn * Yd - (wn**2) * Y
        qdd = Aw * Ydd - eps * ws * (q**2 - 1.0) * qd - (ws**2) * q
        Yd += dt * Ydd
        Y += dt * Yd
        qd += dt * qdd
        q += dt * qd
        if k > 3500:
            peaks.append(abs(Y))
    return float(max(peaks))

def run_fsi_viv_benchmark():
    amp_off = sim_viv(2.2)
    amp_lock = sim_viv(5.0)
    amp_high = sim_viv(9.0)
    return {"amp_Ur2_2": amp_off, "amp_lockin_Ur5_0": amp_lock, "amp_Ur9_0": amp_high, "lockin_gain_x": amp_lock / amp_off}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_fsi_viv_benchmark()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("FSI Bluff-Cylinder VIV Lock-In:", res)
