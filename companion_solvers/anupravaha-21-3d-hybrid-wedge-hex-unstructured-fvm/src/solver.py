import csv, os
import numpy as np

def run_3d_hybrid_wedge_hex_fvm():
    nx, ny, nz = 4, 4, 4
    pts = []
    idx = lambda i, j, k: (k * (ny + 1) + j) * (nx + 1) + i
    for k in range(nz + 1):
        for j in range(ny + 1):
            for i in range(nx + 1):
                x0, y0, z0 = i / nx, j / ny, k / nz
                x = x0 + 0.08 * np.sin(np.pi * x0) * np.sin(np.pi * y0) * np.sin(np.pi * z0)
                y = y0 + 0.08 * np.sin(np.pi * x0) * np.sin(np.pi * y0) * np.sin(np.pi * z0)
                z = z0 + 0.06 * np.sin(np.pi * x0) * np.sin(np.pi * y0) * np.sin(np.pi * z0)
                pts.append([x, y, z])
    pts = np.array(pts)

    cells = []
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                n000, n100 = idx(i, j, k), idx(i + 1, j, k)
                n110, n010 = idx(i + 1, j + 1, k), idx(i, j + 1, k)
                n001, n101 = idx(i, j, k + 1), idx(i + 1, j, k + 1)
                n111, n011 = idx(i + 1, j + 1, k + 1), idx(i, j + 1, k + 1)
                if i < nx // 2:
                    # Split into two 6-node wedges (outward faces)
                    cells.append(("wedge", [
                        [n000, n010, n110], [n001, n111, n011],
                        [n000, n110, n111, n001], [n110, n010, n011, n111], [n010, n000, n001, n011]
                    ]))
                    cells.append(("wedge", [
                        [n000, n110, n100], [n001, n101, n111],
                        [n000, n100, n101, n001], [n100, n110, n111, n101], [n110, n000, n001, n111]
                    ]))
                else:
                    cells.append(("hex", [
                        [n000, n010, n110, n100], [n001, n101, n111, n011],
                        [n000, n100, n101, n001], [n100, n110, n111, n101],
                        [n110, n010, n011, n111], [n010, n000, n001, n011]
                    ]))

    max_gcl = 0.0
    total_vol = 0.0
    centers = []
    cell_verts = []
    for ctype, faces in cells:
        s_sum = np.zeros(3)
        v_cell = 0.0
        c_approx = pts[list({v for f in faces for v in f})].mean(axis=0)
        for f in faces:
            fc = pts[f].mean(axis=0)
            sf = np.zeros(3)
            cf_acc = np.zeros(3)
            a_acc = 0.0
            for m in range(len(f)):
                p1, p2 = pts[f[m]], pts[f[(m + 1) % len(f)]]
                tri_s = 0.5 * np.cross(p1 - fc, p2 - fc)
                if np.dot(tri_s, fc - c_approx) < 0:
                    tri_s = -tri_s
                sf += tri_s
                a_tri = np.linalg.norm(tri_s)
                tc = (fc + p1 + p2) / 3.0
                cf_acc += a_tri * tc
                a_acc += a_tri
                v_cell += np.dot(tc, tri_s) / 3.0
            s_sum += sf
        max_gcl = max(max_gcl, float(np.linalg.norm(s_sum)))
        total_vol += v_cell
        centers.append(c_approx)
        cell_verts.append(list({v for f in faces for v in f}))

    centers = np.array(centers)
    # 3D WLSQ gradient verification on phi = 1.7 + 2.3 x - 1.4 y + 0.9 z
    exact_g = np.array([2.3, -1.4, 0.9])
    phi = 1.7 + centers @ exact_g
    v2c = {}
    for ci, vs in enumerate(cell_verts):
        for v in vs:
            v2c.setdefault(v, set()).add(ci)
    max_grad_err = 0.0
    for ci, vs in enumerate(cell_verts):
        nbrs = sorted({nb for v in vs for nb in v2c[v] if nb != ci})
        dx = centers[nbrs] - centers[ci]
        w = 1.0 / np.sum(dx**2, axis=1)
        M = (dx * w[:, None]).T @ dx
        rhs = (dx * w[:, None]).T @ (phi[nbrs] - phi[ci])
        g_num = np.linalg.solve(M, rhs)
        max_grad_err = max(max_grad_err, float(np.linalg.norm(g_num - exact_g)))

    return {"n_cells_3d": len(cells), "max_gcl_3d": max_gcl, "vol_err": abs(total_vol - 1.0), "wlsq3d_linear_err": max_grad_err}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_3d_hybrid_wedge_hex_fvm()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("3D Hybrid Wedge+Hex FVM:", res)
