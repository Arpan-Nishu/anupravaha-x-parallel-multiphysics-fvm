import csv, os
import numpy as np
from scipy.sparse.linalg import gmres, LinearOperator

def run_block_schur_oseen():
    n = 12
    nu = 2 * n * n
    np_d = n * n
    h = 1.0 / n

    # Stabilized collocated Oseen block system [F, B^T; B, -eps_p L_p]
    L1 = np.zeros((np_d, np_d))
    Gx = np.zeros((np_d, np_d))
    Gy = np.zeros((np_d, np_d))
    for j in range(n):
        for i in range(n):
            u = j * n + i
            L1[u, u] = 4.0 / h**2 + 1.5 / h
            if i > 0: L1[u, u - 1] = -1.0 / h**2 - 1.5 / h; Gx[u, u - 1] = -0.5 / h
            if i < n - 1: L1[u, u + 1] = -1.0 / h**2; Gx[u, u + 1] = 0.5 / h
            if j > 0: L1[u, u - n] = -1.0 / h**2; Gy[u, u - n] = -0.5 / h
            if j < n - 1: L1[u, u + n] = -1.0 / h**2; Gy[u, u + n] = 0.5 / h

    F = np.block([[L1, np.zeros_like(L1)], [np.zeros_like(L1), L1]])
    BT = np.vstack([Gx, Gy])
    B = BT.T  # Since Gx^T = -Gx, B = BT^T = -div => B @ BT = (-Gx^T)(-Gx) + (-Gy^T)(-Gy) = Gx^T Gx + Gy^T Gy >= 0!
    C_stab = (0.25 * h**2) * L1 + 1e-4 * np.eye(np_d)
    K = np.block([[F, BT], [B, -C_stab]])
    rhs = np.concatenate([np.ones(nu), np.zeros(np_d)])

    # Upper block-triangular Murphy-Golub-Wathen / Cahouet-Chabard Schur preconditioner
    F_inv = np.linalg.inv(F)
    S_hat = C_stab + B @ F_inv @ BT
    S_hat_inv = np.linalg.inv(S_hat)

    def apply_P_inv(r):
        ru, rp = r[:nu], r[nu:]
        zp = -S_hat_inv @ rp
        zu = F_inv @ (ru - BT @ zp)
        return np.concatenate([zu, zp])

    P_op = LinearOperator(K.shape, matvec=apply_P_inv)
    it_raw = [0]
    gmres(K, rhs, rtol=1e-10, restart=60, maxiter=200, callback=lambda _: it_raw.__setitem__(0, it_raw[0] + 1), callback_type="pr_norm")
    it_schur = [0]
    sol, _ = gmres(K, rhs, M=P_op, rtol=1e-10, restart=60, callback=lambda _: it_schur.__setitem__(0, it_schur[0] + 1), callback_type="pr_norm")
    rel_res = float(np.linalg.norm(rhs - K @ sol) / np.linalg.norm(rhs))
    return {"iters_unpreconditioned": it_raw[0], "iters_block_schur": it_schur[0], "speedup_x": it_raw[0] / it_schur[0], "rel_res": rel_res}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_block_schur_oseen()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Block-Schur Coupled Oseen Preconditioner:", res)
