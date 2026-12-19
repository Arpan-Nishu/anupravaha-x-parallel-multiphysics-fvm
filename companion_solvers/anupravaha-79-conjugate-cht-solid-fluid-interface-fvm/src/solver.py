import csv, os
import numpy as np

def run_cht_trilayer_fvm():
    # Copper (L1=0.01, k1=385) | Water film (L2=0.004, k2=0.61) | Polymer casing (L3=0.006, k3=0.25)
    layers = [(0.010, 385.0, 20), (0.004, 0.61, 30), (0.006, 0.25, 20)]
    Th, Tc = 360.0, 300.0
    dxs, ks = [], []
    for L_seg, k_seg, n_seg in layers:
        dxs.extend([L_seg / n_seg] * n_seg)
        ks.extend([k_seg] * n_seg)
    dxs, ks = np.array(dxs), np.array(ks)
    N = len(dxs)

    A = np.zeros((N, N))
    b = np.zeros(N)
    for i in range(N):
        if i == 0:
            gw = ks[0] / (0.5 * dxs[0]); A[i, i] += gw; b[i] += gw * Th
        else:
            gw = 1.0 / (0.5 * dxs[i - 1] / ks[i - 1] + 0.5 * dxs[i] / ks[i])
            A[i, i] += gw; A[i, i - 1] -= gw
        if i == N - 1:
            ge = ks[-1] / (0.5 * dxs[-1]); A[i, i] += ge; b[i] += ge * Tc
        else:
            ge = 1.0 / (0.5 * dxs[i] / ks[i] + 0.5 * dxs[i + 1] / ks[i + 1])
            A[i, i] += ge; A[i, i + 1] -= ge

    T = np.linalg.solve(A, b)
    q_in = (ks[0] / (0.5 * dxs[0])) * (Th - T[0])
    q_out = (ks[-1] / (0.5 * dxs[-1])) * (T[-1] - Tc)
    R_tot = sum(L_s / k_s for L_s, k_s, _ in layers)
    q_exact = (Th - Tc) / R_tot
    return {"q_fvm_W_m2": float(q_in), "q_exact_W_m2": float(q_exact), "flux_rel_err": abs(q_in - q_exact) / q_exact, "in_out_jump": abs(q_in - q_out)}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_cht_trilayer_fvm()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Conjugate Heat Transfer Trilayer FVM:", res)
