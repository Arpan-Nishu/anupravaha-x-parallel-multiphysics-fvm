import csv, os, math
import numpy as np

def solve_transcendental_lambda(Ste):
    lo, hi = 1e-6, 3.0
    for _ in range(70):
        mid = 0.5 * (lo + hi)
        val = mid * math.exp(mid**2) * math.erf(mid) - Ste / math.sqrt(math.pi)
        if val < 0: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)

def run_stefan_front_benchmark():
    Ste = 0.50
    alpha = 1.0
    lam = solve_transcendental_lambda(Ste)
    # Landau front-tracking ODE + spatial FVM: ds/dt = -(alpha * Ste / s) * (dtheta/dxi)|_{xi=1}
    # On immobilized coordinate xi = x / s(t) in [0, 1], quasi-steady profile refined by transient PDE
    N = 50
    dxi = 1.0 / N
    xi = np.linspace(0.0, 1.0, N + 1)
    t0, t_end = 0.05, 0.45
    s = 2.0 * lam * math.sqrt(alpha * t0)
    theta = np.array([math.erf(lam * z) / math.erf(lam) for z in xi])  # 0 at wall, 1 at interface
    dt = 2e-4
    t = t0
    while t < t_end:
        # Implicit step for theta_t = (alpha / s^2) theta_{xi,xi} + (xi * ds_dt / s) theta_xi
        dth_dxi_1 = (3.0 * theta[-1] - 4.0 * theta[-2] + theta[-3]) / (2.0 * dxi)
        ds_dt = Ste * alpha * dth_dxi_1 / s
        A = np.eye(N + 1)
        b = theta.copy()
        b[0], b[-1] = 0.0, 1.0
        r = dt * alpha / ((s**2) * (dxi**2))
        for i in range(1, N):
            c_adv = dt * xi[i] * ds_dt / (2.0 * s * dxi)
            A[i, i] = 1.0 + 2.0 * r
            A[i, i - 1] = -r + c_adv
            A[i, i + 1] = -r - c_adv
        theta = np.linalg.solve(A, b)
        s += dt * ds_dt
        t += dt
    s_ex = 2.0 * lam * math.sqrt(alpha * t)
    return {"stefan_Ste": Ste, "lambda_exact": lam, "s_fvm": float(s), "s_exact": s_ex, "front_rel_err": abs(s - s_ex) / s_ex}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_stefan_front_benchmark()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Neumann-Stefan Moving Front:", res)
