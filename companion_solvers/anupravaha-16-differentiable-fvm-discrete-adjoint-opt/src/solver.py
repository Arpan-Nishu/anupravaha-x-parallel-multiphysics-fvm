import csv, os
import numpy as np
from scipy.optimize import minimize

def build_fvm_system(theta, n=10):
    # Supports both real float64 and complex128 (for Martins-Sturdza-Alonso complex-step verification!)
    m = n * n
    dtype = np.complex128 if np.iscomplexobj(theta) else np.float64
    sig = 1.0 / (1.0 + np.exp(-theta))
    k = 0.15 + 4.85 * sig
    dk_dtheta = 4.85 * sig * (1.0 - sig)

    A = np.zeros((m, m), dtype=dtype)
    b = np.ones(m, dtype=dtype) * (1.0 / m)
    edges = []
    for j in range(n):
        for i in range(n):
            p = j * n + i
            if i + 1 < n:
                q = j * n + (i + 1)
                edges.append((p, q))
            if j + 1 < n:
                q = (j + 1) * n + i
                edges.append((p, q))
            b_faces = (1 if i == 0 else 0) + (1 if i == n - 1 else 0) + (1 if j == 0 else 0) + (1 if j == n - 1 else 0)
            if b_faces > 0:
                A[p, p] += b_faces * 2.0 * k[p]

    for p, q in edges:
        ke = 0.5 * (k[p] + k[q])
        A[p, p] += ke
        A[q, q] += ke
        A[p, q] -= ke
        A[q, p] -= ke

    return A, b, k, dk_dtheta, edges, n

def eval_objective_only(theta, n=10, reg=5e-6):
    A, b, k, _, _, _ = build_fvm_system(theta, n)
    T = np.linalg.solve(A, b)
    return 0.5 * np.sum(T * T) + reg * np.sum(k)

def eval_objective_and_adjoint_grad(theta, n=10, reg=5e-6):
    A, b, k, dk_dtheta, edges, _ = build_fvm_system(theta, n)
    m = n * n
    T = np.linalg.solve(A, b)
    J = 0.5 * float(np.dot(T, T)) + reg * float(np.sum(k))
    lam = np.linalg.solve(A.T, -T)

    dJ_dk = np.full(m, reg)
    for j in range(n):
        for i in range(n):
            p = j * n + i
            b_faces = (1 if i == 0 else 0) + (1 if i == n - 1 else 0) + (1 if j == 0 else 0) + (1 if j == n - 1 else 0)
            if b_faces > 0:
                dJ_dk[p] += lam[p] * (2.0 * b_faces) * T[p]
    for p, q in edges:
        contrib = 0.5 * (lam[p] - lam[q]) * (T[p] - T[q])
        dJ_dk[p] += contrib
        dJ_dk[q] += contrib

    grad_theta = dJ_dk * dk_dtheta
    return J, grad_theta

def run_adjoint_verification_and_topology_opt():
    rng = np.random.default_rng(42)
    n = 10
    theta0 = rng.normal(-0.8, 0.4, size=n * n)
    J0, adj_grad = eval_objective_and_adjoint_grad(theta0, n)

    # Martins-Sturdza-Alonso (2003) Complex-Step Sensitivity Verification (eps = 1e-30, zero cancellation!)
    eps_cs = 1e-30
    max_rel_err = 0.0
    for idx in range(10):
        tc = theta0.astype(np.complex128)
        tc[idx] += 1j * eps_cs
        cs_deriv = float(np.imag(eval_objective_only(tc, n)) / eps_cs)
        err = abs(adj_grad[idx] - cs_deriv) / max(abs(cs_deriv), 1e-15)
        max_rel_err = max(max_rel_err, err)

    opt = minimize(lambda th: eval_objective_and_adjoint_grad(th, n), theta0, jac=True, method="L-BFGS-B", options={"maxiter": 40})
    J_opt = float(opt.fun)
    return {
        "design_vars": n * n,
        "adjoint_vs_complex_step_rel_err": float(max_rel_err),
        "J_initial": J0,
        "J_optimized": J_opt,
        "reduction_pct": 100.0 * (J0 - J_opt) / J0,
    }

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_adjoint_verification_and_topology_opt()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("Discrete Adjoint FVM Optimization:", res)
