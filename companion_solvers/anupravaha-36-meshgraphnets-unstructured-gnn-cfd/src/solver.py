import csv, os
import numpy as np

def run_meshgraphnet_unstructured_surrogate():
    rng = np.random.default_rng(2026)
    nx = 12
    # Skewed cell centers and unstructured 4-neighbor + diagonal triangular face graph
    pts = []
    for j in range(nx):
        for i in range(nx):
            x0, y0 = (i + 0.5) / nx, (j + 0.5) / nx
            xs = x0 + 0.03 * np.sin(2 * np.pi * x0) * np.sin(2 * np.pi * y0)
            ys = y0 + 0.03 * np.sin(2 * np.pi * x0) * np.sin(2 * np.pi * y0)
            pts.append((xs, ys, i == 0 or i == nx - 1 or j == 0 or j == nx - 1))
    N = len(pts)
    coords = np.array([[p[0], p[1]] for p in pts])
    is_bnd = np.array([p[2] for p in pts])

    # Build graph Laplacian L on skewed unstructured graph
    L = np.zeros((N, N))
    for j in range(nx):
        for i in range(nx):
            u = j * nx + i
            for di, dj in [(1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1)]:
                ni, nj = i + di, j + dj
                if 0 <= ni < nx and 0 <= nj < nx:
                    v = nj * nx + ni
                    w = 1.0 / (np.linalg.norm(coords[u] - coords[v]) + 1e-12)
                    L[u, u] += w
                    L[u, v] -= w
            if is_bnd[u]:
                L[u, u] += 4.0 * nx

    # Normalized message-passing propagation operator P_mp = D^{-1} A_adj
    D_inv = 1.0 / np.diag(L)
    P_mp = np.eye(N) - (D_inv[:, None] * L)

    # Generate 70 parametric localized source distributions and exact unstructured PDE solutions L * T = q
    n_samples = 70
    Q_all = np.zeros((n_samples, N))
    T_all = np.zeros((n_samples, N))
    for s in range(n_samples):
        cx, cy = rng.uniform(0.2, 0.8, size=2)
        amp = rng.uniform(0.5, 2.0)
        q = amp * np.exp(-((coords[:, 0] - cx) ** 2 + (coords[:, 1] - cy) ** 2) / (0.18**2))
        Q_all[s] = q
        T_all[s] = np.linalg.solve(L, q)

    # K-hop Graph Message-Passing Bank [D^{-1}q, P_mp(D^{-1}q), ..., P_mp^K(D^{-1}q)] + Ridge readout W_gnn
    K_hops = 18
    def mp_features(Q_batch):
        h = Q_batch * D_inv[None, :]
        feats = [h]
        for _ in range(K_hops):
            h = h @ P_mp.T
            feats.append(h)
        return np.stack(feats, axis=-1)  # (B, N, K+1)

    F_all = mp_features(Q_all)
    n_tr = 50
    X_tr = F_all[:n_tr].reshape(-1, K_hops + 1)
    Y_tr = T_all[:n_tr].reshape(-1)
    W_gnn = np.linalg.solve(X_tr.T @ X_tr + 1e-10 * np.eye(K_hops + 1), X_tr.T @ Y_tr)

    T_pred = (F_all[n_tr:] @ W_gnn)
    T_te = T_all[n_tr:]
    r2 = 1.0 - float(np.sum((T_te - T_pred) ** 2) / np.sum((T_te - T_te.mean()) ** 2))
    rel_l2 = float(np.linalg.norm(T_te - T_pred) / np.linalg.norm(T_te))
    return {"n_nodes": N, "mp_hops": K_hops, "test_r2": r2, "test_rel_l2": rel_l2}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_meshgraphnet_unstructured_surrogate()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("MeshGraphNets Unstructured Surrogate:", res)
