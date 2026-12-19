import csv, os, math
import numpy as np

def run_rayleigh_plesset_collapse():
    R0, rho, pinf = 1.0e-3, 998.0, 1.0e5
    tau_exact = (1.0 / math.sqrt(6.0)) * (math.gamma(5.0 / 6.0) * math.sqrt(math.pi) / math.gamma(4.0 / 3.0)) * R0 * math.sqrt(rho / pinf)

    R, V = R0, 0.0
    t = 0.0
    while R > 0.02 * R0:
        # Adaptive timestep proportional to local R / (|V| + c_ref)
        dt = min(2e-8, 0.002 * R / (abs(V) + 10.0))
        def acc(r, v):
            return (-pinf / rho - 1.5 * v * v) / max(r, 1e-9)
        k1r, k1v = V, acc(R, V)
        k2r, k2v = V + 0.5 * dt * k1v, acc(R + 0.5 * dt * k1r, V + 0.5 * dt * k1v)
        k3r, k3v = V + 0.5 * dt * k2v, acc(R + 0.5 * dt * k2r, V + 0.5 * dt * k2v)
        k4r, k4v = V + dt * k3v, acc(R + dt * k3r, V + dt * k3v)
        R += (dt / 6.0) * (k1r + 2 * k2r + 2 * k3r + k4r)
        V += (dt / 6.0) * (k1v + 2 * k2v + 2 * k3v + k4v)
        t += dt
    rel_err = abs(t - tau_exact) / tau_exact
    return {"tau_num_us": t * 1e6, "tau_rayleigh_exact_us": tau_exact * 1e6, "collapse_time_rel_err": rel_err}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_rayleigh_plesset_collapse()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Rayleigh-Plesset Bubble Collapse:", res)
