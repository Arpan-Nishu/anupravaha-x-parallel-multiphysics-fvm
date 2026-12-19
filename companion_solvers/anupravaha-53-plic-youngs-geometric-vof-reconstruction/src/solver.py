import csv, os
import numpy as np

def clip_unit_square_area(nx, ny, c):
    # Sutherland-Hodgman clip of unit square against nx*x + ny*y <= c
    poly = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
    out = []
    for k in range(len(poly)):
        p1, p2 = poly[k], poly[(k + 1) % len(poly)]
        v1 = nx * p1[0] + ny * p1[1] - c
        v2 = nx * p2[0] + ny * p2[1] - c
        if v1 <= 0:
            out.append(p1)
        if (v1 < 0 < v2) or (v2 < 0 < v1):
            t = v1 / (v1 - v2)
            out.append((p1[0] + t * (p2[0] - p1[0]), p1[1] + t * (p2[1] - p1[1])))
    if len(out) < 3:
        return 0.0
    area = 0.0
    for k in range(len(out)):
        x1, y1 = out[k]
        x2, y2 = out[(k + 1) % len(out)]
        area += 0.5 * (x1 * y2 - x2 * y1)
    return abs(area)

def invert_plic_c(nx, ny, alpha):
    c_min = min(0.0, nx) + min(0.0, ny)
    c_max = max(0.0, nx) + max(0.0, ny)
    lo, hi = c_min, c_max
    for _ in range(64):
        mid = 0.5 * (lo + hi)
        if clip_unit_square_area(nx, ny, mid) < alpha:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

def run_plic_vof_benchmark():
    rng = np.random.default_rng(2026)
    max_vol_err = 0.0
    for _ in range(150):
        th = rng.uniform(0, 2 * np.pi)
        nx, ny = float(np.cos(th)), float(np.sin(th))
        alpha = float(rng.uniform(0.01, 0.99))
        c_star = invert_plic_c(nx, ny, alpha)
        err = abs(clip_unit_square_area(nx, ny, c_star) - alpha)
        max_vol_err = max(max_vol_err, err)
    return {"n_random_tests": 150, "max_volume_fraction_err": max_vol_err}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_plic_vof_benchmark()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("PLIC-VOF Geometric Reconstruction:", res)
