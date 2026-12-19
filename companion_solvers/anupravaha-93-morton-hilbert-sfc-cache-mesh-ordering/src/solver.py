import csv, os
import numpy as np

def morton3d_encode(ix, iy, iz):
    code = np.zeros_like(ix, dtype=np.int64)
    for b in range(16):
        code |= ((ix >> b) & 1) << (3 * b)
        code |= ((iy >> b) & 1) << (3 * b + 1)
        code |= ((iz >> b) & 1) << (3 * b + 2)
    return code

def run_morton_sfc_3d_benchmark():
    rng = np.random.default_rng(2026)
    n = 16  # 16^3 = 4096 3D cells
    gx, gy, gz = np.meshgrid(np.arange(n), np.arange(n), np.arange(n), indexing="ij")
    pts_i = np.column_stack([gx.ravel(), gy.ravel(), gz.ravel()])
    N = len(pts_i)

    # Build 3D 6-neighbor face list on natural grid, then measure stride under scrambled CAD vs Morton SFC
    id_grid = np.arange(N).reshape(n, n, n)
    faces = []
    for i in range(n):
        for j in range(n):
            for k in range(n):
                u = id_grid[i, j, k]
                if i + 1 < n: faces.append((u, id_grid[i + 1, j, k]))
                if j + 1 < n: faces.append((u, id_grid[i, j + 1, k]))
                if k + 1 < n: faces.append((u, id_grid[i, j, k + 1]))
    faces = np.array(faces)

    cad_rank = rng.permutation(N)
    mean_stride_cad = float(np.mean(np.abs(cad_rank[faces[:, 0]] - cad_rank[faces[:, 1]])))

    codes = morton3d_encode(pts_i[:, 0], pts_i[:, 1], pts_i[:, 2])
    morton_order = np.argsort(codes)
    morton_rank = np.empty(N, dtype=int)
    morton_rank[morton_order] = np.arange(N)
    mean_stride_morton = float(np.mean(np.abs(morton_rank[faces[:, 0]] - morton_rank[faces[:, 1]])))

    return {"n_cells_3d": N, "mean_stride_cad": mean_stride_cad, "mean_stride_morton": mean_stride_morton, "stride_compression_x": mean_stride_cad / mean_stride_morton}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_morton_sfc_3d_benchmark()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("3D Morton Z-Order SFC Ordering:", res)
