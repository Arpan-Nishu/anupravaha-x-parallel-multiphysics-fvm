import csv, os
import numpy as np
from scipy.sparse.linalg import gmres, LinearOperator

def run_ras_ddm_benchmark():
    n = 24
    N = n * n
    h = 1.0 / n
    # Nonsymmetric 2D advection-diffusion FVM matrix
    A = np.zeros((N, N))
    for j in range(n):
        for i in range(n):
            u = j * n + i
            A[u, u] = 4.0 / h**2 + 3.0 / h
            if i > 0: A[u, u - 1] = -1.0 / h**2 - 2.0 / h
            if i < n - 1: A[u, u + 1] = -1.0 / h**2
            if j > 0: A[u, u - n] = -1.0 / h**2 - 1.0 / h
            if j < n - 1: A[u, u + n] = -1.0 / h**2
    b = np.ones(N)

    def make_ras_precond(delta):
        # 2x2 non-overlapping quadrant ownership + delta halo ring overlap
        blocks = []
        for qx in range(2):
            for qy in range(2):
                x0, x1 = qx * (n // 2), (qx + 1) * (n // 2)
                y0, y1 = qy * (n // 2), (qy + 1) * (n // 2)
                ox0, ox1 = max(0, x0 - delta), min(n, x1 + delta)
                oy0, oy1 = max(0, y0 - delta), min(n, y1 + delta)
                ov_ids = [jj * n + ii for jj in range(oy0, oy1) for ii in range(ox0, ox1)]
                own_mask = [(x0 <= (idx % n) < x1) and (y0 <= (idx // n) < y1) for idx in ov_ids]
                A_sub_inv = np.linalg.inv(A[np.ix_(ov_ids, ov_ids)])
                blocks.append((np.array(ov_ids), np.array(own_mask), A_sub_inv))

        def apply_ras(r):
            z = np.zeros_like(r)
            for ov_ids, own_mask, A_inv in blocks:
                sol = A_inv @ r[ov_ids]
                z[ov_ids[own_mask]] = sol[own_mask]
            return z

        return LinearOperator((N, N), matvec=apply_ras)

    iters_bjac = [0]
    gmres(A, b, M=make_ras_precond(0), rtol=1e-10, restart=40, callback=lambda _: iters_bjac.__setitem__(0, iters_bjac[0] + 1), callback_type="pr_norm")
    iters_ras2 = [0]
    x_ras, info = gmres(A, b, M=make_ras_precond(2), rtol=1e-10, restart=40, callback=lambda _: iters_ras2.__setitem__(0, iters_ras2[0] + 1), callback_type="pr_norm")
    rel_res = float(np.linalg.norm(b - A @ x_ras) / np.linalg.norm(b))
    return {"iters_block_jacobi": iters_bjac[0], "iters_ras_overlap2": iters_ras2[0], "iter_speedup_x": iters_bjac[0] / iters_ras2[0], "final_rel_res": rel_res}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_ras_ddm_benchmark()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Restricted Additive Schwarz DDM:", res)
