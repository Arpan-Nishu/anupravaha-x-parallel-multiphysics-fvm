import csv, math, os
import numpy as np

def build_and_partition_hybrid_mesh(nx=20, ny=18, skew=0.14, n_parts=4):
    verts = np.zeros(((nx + 1) * (ny + 1), 2))
    vid = lambda i, j: j * (nx + 1) + i
    for j in range(ny + 1):
        for i in range(nx + 1):
            x0, y0 = i / nx, j / ny
            x, y = x0, y0
            if 0 < i < nx and 0 < j < ny:
                x += skew / nx * math.sin(2 * math.pi * x0) * math.sin(2 * math.pi * y0)
                y += skew / ny * math.sin(math.pi * x0) * math.sin(2 * math.pi * y0)
            verts[vid(i, j)] = [x, y]

    cells = []
    for j in range(ny):
        for i in range(nx):
            v00, v10, v11, v01 = vid(i, j), vid(i + 1, j), vid(i + 1, j + 1), vid(i, j + 1)
            if (i + j) % 2 == 1:
                cells.append([v00, v10, v11])
                cells.append([v00, v11, v01])
            else:
                cells.append([v00, v10, v11, v01])

    areas, centroids, gcl_errs = [], [], []
    for c in cells:
        pts = verts[c]
        vm = pts.mean(axis=0)
        vol = 0.0
        cent = np.zeros(2)
        s_sum = np.zeros(2)
        m = len(c)
        for k in range(m):
            a, b = pts[k], pts[(k + 1) % m]
            sub_a = 0.5 * abs((a[0] - vm[0]) * (b[1] - vm[1]) - (a[1] - vm[1]) * (b[0] - vm[0]))
            vol += sub_a
            cent += sub_a * (vm + a + b) / 3.0
            edge = b - a
            sf = np.array([edge[1], -edge[0]])
            if np.dot(0.5 * (a + b) - vm, sf) < 0:
                sf = -sf
            s_sum += sf
        areas.append(vol)
        centroids.append(cent / vol)
        gcl_errs.append(float(np.linalg.norm(s_sum)))

    centroids = np.array(centroids)
    # 2D Recursive Coordinate Bisection (4 subdomains)
    order_x = np.argsort(centroids[:, 0])
    mid = len(cells) // 2
    part_id = np.zeros(len(cells), dtype=int)
    left, right = order_x[:mid], order_x[mid:]
    part_id[left[np.argsort(centroids[left, 1])[: len(left) // 2]]] = 0
    part_id[left[np.argsort(centroids[left, 1])[len(left) // 2 :]]] = 1
    part_id[right[np.argsort(centroids[right, 1])[: len(right) // 2]]] = 2
    part_id[right[np.argsort(centroids[right, 1])[len(right) // 2 :]]] = 3

    counts = [int((part_id == p).sum()) for p in range(4)]
    return {
        "num_cells": len(cells),
        "num_tri": sum(1 for c in cells if len(c) == 3),
        "num_quad": sum(1 for c in cells if len(c) == 4),
        "total_area": float(sum(areas)),
        "max_gcl_error": float(max(gcl_errs)),
        "load_imbalance_pct": 100.0 * (max(counts) - min(counts)) / (len(cells) / 4.0),
    }

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    m = build_and_partition_hybrid_mesh()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(m.keys()))
        w.writeheader()
        w.writerow(m)
    print("Mesh & Partition Metrics:", m)
