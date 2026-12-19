import csv, os
import numpy as np

def sharp_front(x, y):
    r = np.hypot(x - 0.3, y - 0.3)
    return np.tanh((r - 0.42) / 0.018)

def quad_interp_error(x0, y0, h):
    # Bilinear corner interpolant vs 4x4 sub-quadrature exact front L2 error on leaf [x0, x0+h]x[y0, y0+h]
    c00, c10 = sharp_front(x0, y0), sharp_front(x0 + h, y0)
    c01, c11 = sharp_front(x0, y0 + h), sharp_front(x0 + h, y0 + h)
    s = np.array([0.125, 0.375, 0.625, 0.875])
    SX, SY = np.meshgrid(s, s)
    uh = (1 - SX) * (1 - SY) * c00 + SX * (1 - SY) * c10 + (1 - SX) * SY * c01 + SX * SY * c11
    uex = sharp_front(x0 + SX * h, y0 + SY * h)
    err2 = float(np.mean((uh - uex) ** 2) * (h**2))
    # Kelly-style local curvature/jump indicator from 2nd differences
    uc = sharp_front(x0 + 0.5 * h, y0 + 0.5 * h)
    eta = h * abs(0.25 * (c00 + c10 + c01 + c11) - uc)
    return err2, eta

def run_quadtree_amr_benchmark():
    # Start with 8x8 base grid (level 3) and refine up to level 6 (equivalent fine resolution 64x64 = 4096 cells)
    leaves = [(i / 8.0, j / 8.0, 1.0 / 8.0, 3) for i in range(8) for j in range(8)]
    for _ in range(3):
        scored = [(x0, y0, h, lv, *quad_interp_error(x0, y0, h)) for (x0, y0, h, lv) in leaves]
        max_eta = max(s[5] for s in scored)
        next_leaves = []
        for x0, y0, h, lv, _, eta in scored:
            if lv < 6 and eta > 0.045 * max_eta:
                hh = 0.5 * h
                next_leaves.extend([
                    (x0, y0, hh, lv + 1), (x0 + hh, y0, hh, lv + 1),
                    (x0, y0 + hh, hh, lv + 1), (x0 + hh, y0 + hh, hh, lv + 1),
                ])
            else:
                next_leaves.append((x0, y0, h, lv))
        leaves = next_leaves

    amr_l2 = float(np.sqrt(sum(quad_interp_error(x0, y0, h)[0] for x0, y0, h, _ in leaves)))
    unif_64_l2 = float(np.sqrt(sum(quad_interp_error(i / 64.0, j / 64.0, 1.0 / 64.0)[0] for i in range(64) for j in range(64))))
    unif_16_l2 = float(np.sqrt(sum(quad_interp_error(i / 16.0, j / 16.0, 1.0 / 16.0)[0] for i in range(16) for j in range(16))))

    return {
        "n_amr_leaves": len(leaves),
        "n_uniform_fine": 4096,
        "cell_compression_x": 4096.0 / len(leaves),
        "amr_l2_err": amr_l2,
        "uniform_64_l2_err": unif_64_l2,
        "uniform_16_l2_err": unif_16_l2,
    }

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_quadtree_amr_benchmark()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("Quadtree AMR Benchmark:", res)
