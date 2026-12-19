import csv, math, os
import numpy as np

GAMMA = 1.4

def venkat_slope_vec(wm, wc, wp, dx):
    grad = 0.5 * (wp - wm)
    wmax = np.maximum(np.maximum(wm, wc), wp)
    wmin = np.minimum(np.minimum(wm, wc), wp)
    eps2 = (0.25 * dx) ** 3

    def phi(a, b):
        return (a * a + eps2 + 2.0 * a * b) / (a * a + 2.0 * b * b + a * b + eps2)

    dr = 0.5 * grad
    lr = np.where(dr > 0, phi(wmax - wc, dr), phi(wmin - wc, dr))
    dl = -0.5 * grad
    ll = np.where(dl > 0, phi(wmax - wc, dl), phi(wmin - wc, dl))
    return np.minimum(1.0, np.minimum(lr, ll)) * grad

def hllc_flux(rL, uL, pL, rR, uR, pR):
    aL = np.sqrt(GAMMA * pL / rL)
    aR = np.sqrt(GAMMA * pR / rR)
    SL = np.minimum(uL - aL, uR - aR)
    SR = np.maximum(uL + aL, uR + aR)
    EL = pL / (GAMMA - 1.0) + 0.5 * rL * uL * uL
    ER = pR / (GAMMA - 1.0) + 0.5 * rR * uR * uR

    S_star = (pR - pL + rL * uL * (SL - uL) - rR * uR * (SR - uR)) / (
        rL * (SL - uL) - rR * (SR - uR)
    )

    FL = np.stack([rL * uL, rL * uL * uL + pL, uL * (EL + pL)], axis=-1)
    FR = np.stack([rR * uR, rR * uR * uR + pR, uR * (ER + pR)], axis=-1)
    UL = np.stack([rL, rL * uL, EL], axis=-1)
    UR = np.stack([rR, rR * uR, ER], axis=-1)

    facL = rL * (SL - uL) / (SL - S_star)
    U_starL = np.stack(
        [facL, facL * S_star, facL * (EL / rL + (S_star - uL) * (S_star + pL / (rL * (SL - uL))))],
        axis=-1,
    )
    facR = rR * (SR - uR) / (SR - S_star)
    U_starR = np.stack(
        [facR, facR * S_star, facR * (ER / rR + (S_star - uR) * (S_star + pR / (rR * (SR - uR))))],
        axis=-1,
    )

    F_starL = FL + SL[:, None] * (U_starL - UL)
    F_starR = FR + SR[:, None] * (U_starR - UR)

    out = np.where(
        (SL >= 0)[:, None],
        FL,
        np.where((S_star >= 0)[:, None], F_starL, np.where((SR >= 0)[:, None], F_starR, FR)),
    )
    return out

def exact_sod_rho(x, t):
    aL = math.sqrt(1.4)
    ps, us = 0.30313017805, 0.92745262005
    rsL = ps ** (1.0 / 1.4)
    asL = math.sqrt(1.4 * ps / rsL)
    rsR = 0.125 * ((ps / 0.1 + 1.0 / 6.0) / (1.0 + (ps / 0.1) / 6.0))
    ss = math.sqrt(1.4 * 0.1 / 0.125) * math.sqrt(6.0 / 7.0 * (ps / 0.1) + 1.0 / 7.0)
    out = np.zeros_like(x)
    for idx, xv in enumerate(x):
        xi = (xv - 0.5) / t
        if xi < -aL:
            out[idx] = 1.0
        elif xi < us - asL:
            c = (2.0 / 2.4) * (aL - 0.2 * xi)
            out[idx] = (c / aL) ** (2.0 / 0.4)
        elif xi < us:
            out[idx] = rsL
        elif xi < ss:
            out[idx] = rsR
        else:
            out[idx] = 0.125
    return out

def run_hllc_sod_benchmark(n=240, t_end=0.20):
    dx = 1.0 / n
    x = (np.arange(n) + 0.5) * dx
    rho = np.where(x < 0.5, 1.0, 0.125)
    u = np.zeros(n)
    p = np.where(x < 0.5, 1.0, 0.1)
    U = np.stack([rho, rho * u, p / (GAMMA - 1.0) + 0.5 * rho * u * u], axis=-1)

    def rhs(state):
        r = np.maximum(state[:, 0], 1e-10)
        vel = state[:, 1] / r
        pr = np.maximum((GAMMA - 1.0) * (state[:, 2] - 0.5 * r * vel * vel), 1e-10)
        dr = np.zeros(n); du = np.zeros(n); dp = np.zeros(n)
        dr[1:-1] = venkat_slope_vec(r[:-2], r[1:-1], r[2:], dx)
        du[1:-1] = venkat_slope_vec(vel[:-2], vel[1:-1], vel[2:], dx)
        dp[1:-1] = venkat_slope_vec(pr[:-2], pr[1:-1], pr[2:], dx)

        rL = np.maximum(r[:-1] + 0.5 * dr[:-1], 1e-10)
        uL = vel[:-1] + 0.5 * du[:-1]
        pL = np.maximum(pr[:-1] + 0.5 * dp[:-1], 1e-10)
        rR = np.maximum(r[1:] - 0.5 * dr[1:], 1e-10)
        uR = vel[1:] - 0.5 * du[1:]
        pR = np.maximum(pr[1:] - 0.5 * dp[1:], 1e-10)

        F_int = hllc_flux(rL, uL, pL, rR, uR, pR)
        res = np.zeros_like(state)
        res[1:-1] = -(F_int[1:] - F_int[:-1]) / dx
        return res

    t = 0.0
    while t < t_end - 1e-12:
        r = np.maximum(U[:, 0], 1e-10)
        vel = U[:, 1] / r
        pr = np.maximum((GAMMA - 1.0) * (U[:, 2] - 0.5 * r * vel * vel), 1e-10)
        spd = float(np.max(np.abs(vel) + np.sqrt(GAMMA * pr / r)))
        dt = min(0.42 * dx / spd, t_end - t)
        k1 = rhs(U)
        U1 = U + dt * k1
        k2 = rhs(U1)
        U = 0.5 * (U + U1 + dt * k2)
        t += dt

    rho_ex = exact_sod_rho(x, t_end)
    l1_err = float(np.mean(np.abs(U[:, 0] - rho_ex)))
    return {"cells": n, "rho_l1_err": l1_err, "rho_min": float(U[:, 0].min()), "rho_max": float(U[:, 0].max())}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_hllc_sod_benchmark()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("MUSCL-Venkatakrishnan HLLC Euler Benchmark:", res)
