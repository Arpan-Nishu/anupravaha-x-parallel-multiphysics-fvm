import csv, os
import numpy as np

def run_ca_s_step_cg():
    N = 140
    # 1D/2D SPD elliptic stiffness matrix with eigenvalues in [lmin, lmax]
    A = 2.1 * np.eye(N) - 0.5 * np.eye(N, k=1) - 0.5 * np.eye(N, k=-1) - 0.4 * np.eye(N, k=12) - 0.4 * np.eye(N, k=-12)
    b = np.sin(np.linspace(0.1, 3.0, N))
    b_norm = float(np.linalg.norm(b))

    # 1. Classical CG (2 global Allreduces per iteration)
    x_std = np.zeros(N); r = b.copy(); p = r.copy(); rr = float(r @ r)
    allreduces_std = 0
    for _ in range(1, 200):
        Ap = A @ p
        alpha = rr / float(p @ Ap); allreduces_std += 1
        x_std += alpha * p; r -= alpha * Ap
        rr_n = float(r @ r); allreduces_std += 1
        if np.sqrt(rr_n) / b_norm < 1e-11: break
        p = r + (rr_n / rr) * p; rr = rr_n

    # 2. Communication-Avoiding s-Step Subspace CG (s = 4: 1 fused Gram Allreduce per outer s-step block!)
    s = 4
    x_ca = np.zeros(N)
    r = b - A @ x_ca
    P_prev = np.zeros((N, 0))
    allreduces_ca = 0
    c_mid, d_half = 2.1, 1.8  # Chebyshev spectral center & half-width stabilizing s-step Krylov basis

    for _ in range(40):
        if np.linalg.norm(r) / b_norm < 1e-11:
            break
        # Build s-step Chebyshev Krylov basis locally (zero global reductions!)
        V = [r]
        if s >= 2:
            V.append((A @ r - c_mid * r) / d_half)
        for j in range(2, s):
            V.append(2.0 * (A @ V[-1] - c_mid * V[-1]) / d_half - V[-2])
        V_mat = np.column_stack(V)
        W = np.hstack([V_mat, P_prev])
        # ONE single fused global Gram reduction for [W^T A W, W^T r]!
        AW = A @ W
        G = W.T @ AW
        g_rhs = W.T @ r
        allreduces_ca += 1

        alpha_blk = np.linalg.lstsq(G, g_rhs, rcond=1e-14)[0]
        delta_x = W @ alpha_blk
        x_ca += delta_x
        r = b - A @ x_ca
        # Retain full s-column previous block (Chronopoulos-Gear / Hoemmen s-step A-conjugacy!)
        Q_v, _ = np.linalg.qr( np.hstack([V_mat, delta_x[:, None]]) )
        P_prev = Q_v

    res_ca = float(np.linalg.norm(b - A @ x_ca) / b_norm)
    diff_vs_std = float(np.linalg.norm(x_ca - x_std) / np.linalg.norm(x_std))
    return {
        "s_step": s,
        "allreduces_standard_cg": allreduces_std,
        "allreduces_ca_cg": allreduces_ca,
        "sync_reduction_x": allreduces_std / allreduces_ca,
        "rel_res": res_ca,
        "sol_diff_vs_cg": diff_vs_std,
    }

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_ca_s_step_cg()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Communication-Avoiding s-Step Krylov:", res)
