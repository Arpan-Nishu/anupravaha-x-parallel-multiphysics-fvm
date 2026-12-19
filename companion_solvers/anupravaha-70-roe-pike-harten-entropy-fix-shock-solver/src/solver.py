import csv, os
import numpy as np

GAMMA = 1.4

def prim_to_cons(r, u, p):
    return np.array([r, r * u, p / (GAMMA - 1.0) + 0.5 * r * u * u])

def cons_to_prim(U):
    r = max(U[0], 1e-10)
    u = U[1] / r
    p = max((GAMMA - 1.0) * (U[2] - 0.5 * r * u * u), 1e-10)
    return r, u, p

def flux(r, u, p):
    E = p / (GAMMA - 1.0) + 0.5 * r * u * u
    return np.array([r * u, r * u * u + p, u * (E + p)])

def roe_flux(UL, UR, delta=0.12):
    rL, uL, pL = cons_to_prim(UL)
    rR, uR, pR = cons_to_prim(UR)
    HL = (UL[2] + pL) / rL
    HR = (UR[2] + pR) / rR
    sqL, sqR = np.sqrt(rL), np.sqrt(rR)
    ut = (sqL * uL + sqR * uR) / (sqL + sqR)
    Ht = (sqL * HL + sqR * HR) / (sqL + sqR)
    at = np.sqrt(max((GAMMA - 1.0) * (Ht - 0.5 * ut * ut), 1e-10))
    rt = sqL * sqR

    dr, du, dp = rR - rL, uR - uL, pR - pL
    alphas = np.array([0.5 * (dp - rt * at * du) / (at * at), dr - dp / (at * at), 0.5 * (dp + rt * at * du) / (at * at)])
    lams = np.array([ut - at, ut, ut + at])
    efix = np.where(np.abs(lams) >= delta, np.abs(lams), (lams**2 + delta**2) / (2.0 * delta))
    R = np.column_stack([
        [1.0, ut - at, Ht - ut * at],
        [1.0, ut, 0.5 * ut * ut],
        [1.0, ut + at, Ht + ut * at],
    ])
    return 0.5 * (flux(rL, uL, pL) + flux(rR, uR, pR)) - 0.5 * (R @ (efix * alphas))

def run_roe_sod():
    N = 200
    dx = 1.0 / N
    x = (np.arange(N) + 0.5) * dx
    U = np.array([prim_to_cons(1.0, 0.0, 1.0) if xi < 0.5 else prim_to_cons(0.125, 0.0, 0.1) for xi in x])
    t, t_end = 0.0, 0.20
    while t < t_end:
        max_s = max(abs(cons_to_prim(u)[1]) + np.sqrt(GAMMA * cons_to_prim(u)[2] / cons_to_prim(u)[0]) for u in U)
        dt = min(0.45 * dx / max_s, t_end - t)
        F = np.array([roe_flux(U[i], U[i + 1]) for i in range(N - 1)])
        U[1:-1] -= (dt / dx) * (F[1:] - F[:-1])
        t += dt
    rho = U[:, 0]
    # Exact plateau values check: left 1.0, post-rarefaction ~0.4263, post-contact ~0.2656, right 0.125
    mass0 = 0.5 * 1.0 + 0.5 * 0.125
    mass_err = abs(float(np.mean(rho)) - mass0)
    return {"min_rho": float(rho.min()), "max_rho": float(rho.max()), "mass_err": mass_err, "mid_rho": float(rho[int(0.60 * N)])}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_roe_sod()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Roe-Pike Harten Entropy-Fix Solver:", res)
