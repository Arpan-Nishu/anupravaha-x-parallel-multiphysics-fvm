import csv, os
from collections import deque

def run_rcm_and_multicolor_benchmark(nx=30, ny=30):
    # Hybrid Tri+Quad adjacency in CAD element-block ordering (all triangles first, then quads)
    tri_ids, quad_ids = {}, {}
    next_id = 0
    for j in range(ny):
        for i in range(nx):
            if (i + j) % 2 == 1:
                tri_ids[(i, j, 0)] = next_id; next_id += 1
                tri_ids[(i, j, 1)] = next_id; next_id += 1
    for j in range(ny):
        for i in range(nx):
            if (i + j) % 2 == 0:
                quad_ids[(i, j)] = next_id; next_id += 1
    nc = next_id
    adj = [set() for _ in range(nc)]
    def link(a, b):
        adj[a].add(b); adj[b].add(a)

    def right_rep(i, j):
        return tri_ids[(i, j, 0)] if (i + j) % 2 == 1 else quad_ids[(i, j)]
    def left_rep(i, j):
        return tri_ids[(i, j, 1)] if (i + j) % 2 == 1 else quad_ids[(i, j)]
    def top_rep(i, j):
        return tri_ids[(i, j, 1)] if (i + j) % 2 == 1 else quad_ids[(i, j)]
    def bot_rep(i, j):
        return tri_ids[(i, j, 0)] if (i + j) % 2 == 1 else quad_ids[(i, j)]

    for j in range(ny):
        for i in range(nx):
            if (i + j) % 2 == 1:
                link(tri_ids[(i, j, 0)], tri_ids[(i, j, 1)])
            if i + 1 < nx:
                link(right_rep(i, j), left_rep(i + 1, j))
            if j + 1 < ny:
                link(top_rep(i, j), bot_rep(i, j + 1))

    orig_bw = max(abs(u - v) for u in range(nc) for v in adj[u])

    # RCM BFS from min-degree corner
    start = min(range(nc), key=lambda u: len(adj[u]))
    vis = [False] * nc
    order = []
    q = deque([start]); vis[start] = True
    while q:
        u = q.popleft()
        order.append(u)
        for v in sorted(adj[u], key=lambda x: len(adj[x])):
            if not vis[v]:
                vis[v] = True
                q.append(v)
    order.reverse()
    perm = [0] * nc
    for new_i, old_i in enumerate(order):
        perm[old_i] = new_i
    rcm_bw = max(abs(perm[u] - perm[v]) for u in range(nc) for v in adj[u])

    # Greedy multi-coloring for lock-free parallel Gauss-Seidel
    color = [-1] * nc
    for u in order:
        used = {color[v] for v in adj[u] if color[v] >= 0}
        c = 0
        while c in used:
            c += 1
        color[u] = c
    conflicts = sum(1 for u in range(nc) for v in adj[u] if color[u] == color[v])
    return {
        "num_cells": nc,
        "cad_block_bandwidth": orig_bw,
        "rcm_bandwidth": rcm_bw,
        "compression_ratio": orig_bw / rcm_bw,
        "num_colors": max(color) + 1,
        "color_conflicts": conflicts,
    }

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_rcm_and_multicolor_benchmark()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("RCM & Algebraic Multi-Coloring Benchmark:", res)
