import csv, os
import numpy as np

def run_prism_layer_inflator():
    # Elliptical AUV cross-section (a=0.12 m, b=0.08 m) at Re = 5e5 in water
    a, b = 0.12, 0.08
    U, L, nu = 2.0, 0.25, 1.0e-6
    Re = U * L / nu
    Cf = 0.058 * (Re ** (-0.2))
    u_tau = U * np.sqrt(0.5 * Cf)
    dn1 = 0.85 * nu / u_tau  # target y+ = 0.85

    n_circ = 64
    K_layers = 18
    r_stretch = 1.18
    th = np.linspace(0, 2 * np.pi, n_circ, endpoint=False)

    rings = [np.column_stack([a * np.cos(th), b * np.sin(th)])]
    for k in range(K_layers):
        cur = rings[-1]
        # Compute smoothed outward unit normals from neighbor tangent segments
        tang = np.roll(cur, -1, axis=0) - np.roll(cur, 1, axis=0)
        nrm = np.column_stack([tang[:, 1], -tang[:, 0]])
        nrm /= np.linalg.norm(nrm, axis=1, keepdims=True)
        # Laplacian normal smoothing
        nrm = 0.6 * nrm + 0.2 * (np.roll(nrm, 1, axis=0) + np.roll(nrm, -1, axis=0))
        nrm /= np.linalg.norm(nrm, axis=1, keepdims=True)
        dn = dn1 * (r_stretch**k)
        rings.append(cur + dn * nrm)

    min_area = 1e9
    n_quads = 0
    for k in range(K_layers):
        r_in, r_out = rings[k], rings[k + 1]
        for i in range(n_circ):
            ip = (i + 1) % n_circ
            # CCW quad orientation: outward (+n) x tangent (+t) > 0 -> (r_in[i], r_out[i], r_out[ip], r_in[ip])
            p0, p1, p2, p3 = r_in[i], r_out[i], r_out[ip], r_in[ip]
            area = 0.5 * ((p1[0] - p0[0]) * (p2[1] - p0[1]) - (p1[1] - p0[1]) * (p2[0] - p0[0])) + 0.5 * ((p2[0] - p0[0]) * (p3[1] - p0[1]) - (p2[1] - p0[1]) * (p3[0] - p0[0]))
            min_area = min(min_area, float(area))
            n_quads += 1

    y1_plus = float(dn1 * u_tau / nu)
    return {"n_inflated_quads": n_quads, "first_layer_y_plus": y1_plus, "min_cell_area_m2": min_area}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_prism_layer_inflator()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Advancing-Layer Boundary-Layer Inflator:", res)
