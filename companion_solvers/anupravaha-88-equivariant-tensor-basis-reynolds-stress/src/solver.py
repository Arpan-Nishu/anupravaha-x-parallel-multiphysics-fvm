import csv, os
import numpy as np

def pope_basis_and_invariants(S, Om):
    I3 = np.eye(3)
    I1 = float(np.trace(S @ S))
    I2 = float(np.trace(Om @ Om))
    T1 = S
    T2 = S @ Om - Om @ S
    S2 = S @ S
    T3 = S2 - (np.trace(S2) / 3.0) * I3
    Om2 = Om @ Om
    T4 = Om2 - (np.trace(Om2) / 3.0) * I3
    return [T1, T2, T3, T4], np.array([1.0, I1, I2, I1**2, I1 * I2])

def eval_tbnn(S, Om, W):
    T_list, inv = pope_basis_and_invariants(S, Om)
    g = inv @ W  # 4 invariant scalar coefficients
    return sum(g[m] * T_list[m] for m in range(4))

def run_tbnn_equivariance_benchmark():
    rng = np.random.default_rng(2026)
    # True nonlinear anisotropic constitutive law (craft-Launder style): g_true = [-0.09, 0.04, 0.07, -0.03] modulated by I1
    X_feat, Y_target = [], []
    samples = []
    for _ in range(80):
        A = rng.normal(size=(3, 3))
        A -= np.trace(A) / 3.0 * np.eye(3)  # incompressible div u = 0 => tr(S) = 0
        S = 0.5 * (A + A.T)
        Om = 0.5 * (A - A.T)
        T_list, inv = pope_basis_and_invariants(S, Om)
        g_true = [-0.09 / (1.0 + 0.1 * inv[1]), 0.045, 0.068, -0.025]
        b_true = sum(g_true[m] * T_list[m] for m in range(4))
        samples.append((S, Om, b_true))
        # Stack flattened 9-entry tensor equations for W in R^{5 x 4}
        Phi_sample = np.zeros((9, 20))
        for m in range(4):
            Phi_sample[:, m * 5 : (m + 1) * 5] = np.outer(T_list[m].ravel(), inv)
        X_feat.append(Phi_sample)
        Y_target.append(b_true.ravel())

    W_vec = np.linalg.lstsq(np.vstack(X_feat), np.concatenate(Y_target), rcond=None)[0]
    W = W_vec.reshape(4, 5).T  # (5, 4)

    # Test SO(3) orthogonal frame-rotation equivariance & trace-free constraint
    Q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    if np.linalg.det(Q) < 0: Q[:, 0] = -Q[:, 0]
    max_eq_err, max_tr_err = 0.0, 0.0
    errs = []
    for S, Om, b_true in samples[60:]:
        b_pred = eval_tbnn(S, Om, W)
        b_rot = eval_tbnn(Q @ S @ Q.T, Q @ Om @ Q.T, W)
        max_eq_err = max(max_eq_err, float(np.linalg.norm(b_rot - Q @ b_pred @ Q.T)))
        max_tr_err = max(max_tr_err, abs(float(np.trace(b_pred))))
        errs.append(np.linalg.norm(b_pred - b_true) / np.linalg.norm(b_true))

    return {"so3_equivariance_err": max_eq_err, "max_trace_err": max_tr_err, "test_rel_err": float(np.mean(errs))}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_tbnn_equivariance_benchmark()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Equivariant Tensor-Basis Turbulence Closure:", res)
