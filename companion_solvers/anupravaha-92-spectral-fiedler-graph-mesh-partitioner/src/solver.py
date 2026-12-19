import csv, os
import numpy as np

def run_spectral_fiedler_partitioner():
    # Build an unstructured dumbbell chamber mesh: Left 10x10 chamber + narrow 4x2 throat + Right 10x10 chamber
    coords = []
    for i in range(10):
        for j in range(10):
            coords.append((i, j))
    for i in range(10, 14):
        for j in range(4, 6):
            coords.append((i, j))
    for i in range(14, 24):
        for j in range(10):
            coords.append((i, j))

    # Scramble cell ordering as produced by multi-block CAD meshing!
    rng = np.random.default_rng(2026)
    perm = rng.permutation(len(coords))
    pts = [coords[p] for p in perm]
    N = len(pts)
    pos_to_id = {pt: idx for idx, pt in enumerate(pts)}

    edges = []
    L = np.zeros((N, N))
    for idx, (ix, iy) in enumerate(pts):
        for dx, dy in [(1, 0), (0, 1)]:
            nb = pos_to_id.get((ix + dx, iy + dy))
            if nb is not None:
                edges.append((idx, nb))
                L[idx, idx] += 1.0; L[nb, nb] += 1.0
                L[idx, nb] -= 1.0; L[nb, idx] -= 1.0

    # Naive index bisection on scrambled CAD numbering
    part_naive = np.array([0 if i < N // 2 else 1 for i in range(N)])
    cuts_naive = sum(1 for u, v in edges if part_naive[u] != part_naive[v])

    # Horizontal y-coordinate bisection
    med_y = np.median([p[1] for p in pts])
    part_y = np.array([0 if pts[i][1] < med_y else 1 for i in range(N)])
    cuts_y = sum(1 for u, v in edges if part_y[u] != part_y[v])

    # Spectral Fiedler eigenvector v_2 bisection
    eigvals, eigvecs = np.linalg.eigh(L)
    v2 = eigvecs[:, 1]
    order = np.argsort(v2)
    part_fiedler = np.ones(N, dtype=int)
    part_fiedler[order[: N // 2]] = 0
    cuts_fiedler = sum(1 for u, v in edges if part_fiedler[u] != part_fiedler[v])
    imbalance = abs(int(np.sum(part_fiedler == 0)) - int(np.sum(part_fiedler == 1)))

    return {"n_cells": N, "cuts_cad_index": cuts_naive, "cuts_y_coord": cuts_y, "cuts_fiedler": cuts_fiedler, "imbalance_cells": imbalance}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_spectral_fiedler_partitioner()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Spectral Fiedler Graph Partitioner:", res)
