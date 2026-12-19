import csv, os
import numpy as np

def circumcircle_contains(pts, tri, p_idx):
    ax, ay = pts[tri[0]]; bx, by = pts[tri[1]]; cx, cy = pts[tri[2]]
    px, py = pts[p_idx]
    # Ensure CCW orientation of (a, b, c)
    orient = (bx - ax) * (cy - ay) - (by - ay) * (cx - ax)
    if orient < 0:
        bx, by, cx, cy = cx, cy, bx, by
    dx1, dy1 = ax - px, ay - py
    dx2, dy2 = bx - px, by - py
    dx3, dy3 = cx - px, cy - py
    M = np.array([
        [dx1, dy1, dx1 * dx1 + dy1 * dy1],
        [dx2, dy2, dx2 * dx2 + dy2 * dy2],
        [dx3, dy3, dx3 * dx3 + dy3 * dy3],
    ])
    return float(np.linalg.det(M)) > 1e-11

def bowyer_watson(points):
    # Super-triangle vertices appended at indices N, N+1, N+2
    N = len(points)
    super_pts = np.vstack([points, [[-4.0, -4.0], [6.0, -4.0], [1.0, 6.0]]])
    tris = [(N, N + 1, N + 2)]

    for p in range(N):
        bad = [t for t in tris if circumcircle_contains(super_pts, t, p)]
        edge_counts = {}
        for t in bad:
            for e in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])]:
                key = (min(e), max(e))
                edge_counts[key] = edge_counts.get(key, 0) + 1
        poly_edges = [e for e, cnt in edge_counts.items() if cnt == 1]
        tris = [t for t in tris if t not in bad]
        for u, v in poly_edges:
            ax, ay = super_pts[u]; bx, by = super_pts[v]; cx, cy = super_pts[p]
            if (bx - ax) * (cy - ay) - (by - ay) * (cx - ax) > 0:
                tris.append((u, v, p))
            else:
                tris.append((v, u, p))

    return [t for t in tris if t[0] < N and t[1] < N and t[2] < N]

def run_delaunay_benchmark():
    rng = np.random.default_rng(2026)
    bnd = []
    for s in np.linspace(0.0, 1.0, 9, endpoint=False):
        bnd.extend([[s, 0.0], [1.0, s], [1.0 - s, 1.0], [0.0, 1.0 - s]])
    interior = rng.uniform(0.06, 0.94, size=(49, 2))
    pts = np.vstack([bnd, interior])
    tris = bowyer_watson(pts)

    area = 0.0
    violations = 0
    for t in tris:
        a, b, c = pts[t[0]], pts[t[1]], pts[t[2]]
        area += 0.5 * abs((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]))
        for p in range(len(pts)):
            if p not in t and circumcircle_contains(pts, t, p):
                violations += 1
    return {"n_points": len(pts), "n_triangles": len(tris), "area_err": abs(area - 1.0), "delaunay_violations": violations}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_delaunay_benchmark()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Bowyer-Watson Delaunay Triangulator:", res)
