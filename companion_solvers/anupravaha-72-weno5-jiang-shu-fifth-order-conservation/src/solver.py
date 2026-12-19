import csv, os
import numpy as np

def weno5_reconstruct_plus(f):
    fm2, fm1, f0, fp1, fp2 = np.roll(f, 2), np.roll(f, 1), f, np.roll(f, -1), np.roll(f, -2)
    q0 = (2 * fm2 - 7 * fm1 + 11 * f0) / 6.0
    q1 = (-fm1 + 5 * f0 + 2 * fp1) / 6.0
    q2 = (2 * f0 + 5 * fp1 - fp2) / 6.0
    b0 = (13.0 / 12.0) * (fm2 - 2 * fm1 + f0) ** 2 + 0.25 * (fm2 - 4 * fm1 + 3 * f0) ** 2
    b1 = (13.0 / 12.0) * (fm1 - 2 * f0 + fp1) ** 2 + 0.25 * (fm1 - fp1) ** 2
    b2 = (13.0 / 12.0) * (f0 - 2 * fp1 + fp2) ** 2 + 0.25 * (3 * f0 - 4 * fp1 + fp2) ** 2
    eps = 1e-12
    a0, a1, a2 = 0.1 / ((eps + b0) ** 2), 0.6 / ((eps + b1) ** 2), 0.3 / ((eps + b2) ** 2)
    asum = a0 + a1 + a2
    return (a0 * q0 + a1 * q1 + a2 * q2) / asum

def solve_weno5(N, T_end=0.25):
    dx = 1.0 / N
    x = np.linspace(0.0, 1.0, N, endpoint=False)
    u = np.sin(2.0 * np.pi * x)
    dt = 0.4 * (dx ** (5.0 / 3.0))
    steps = int(np.ceil(T_end / dt))
    dt = T_end / steps

    def rhs(state):
        fh = weno5_reconstruct_plus(state)
        return -(fh - np.roll(fh, 1)) / dx

    for _ in range(steps):
        u1 = u + dt * rhs(u)
        u2 = 0.75 * u + 0.25 * (u1 + dt * rhs(u1))
        u = (1.0 / 3.0) * u + (2.0 / 3.0) * (u2 + dt * rhs(u2))

    u_ex = np.sin(2.0 * np.pi * (x - T_end))
    return float(np.sqrt(np.mean((u - u_ex) ** 2)))

def run_weno5_benchmark():
    e32 = solve_weno5(32)
    e64 = solve_weno5(64)
    p = float(np.log2(e32 / e64))
    return {"err_32": e32, "err_64": e64, "order_p": p}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_weno5_benchmark()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("WENO5-JS Fifth-Order Benchmark:", res)
