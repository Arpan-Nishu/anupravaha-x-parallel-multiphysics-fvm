import csv, os
import numpy as np
from scipy.interpolate import BSpline

def run_kan_bspline_pde():
    # Construct cubic B-spline basis B_m(s) and exact analytical 2nd derivative B_m''(s) on [-1.5, 2.5]
    knots = np.linspace(-1.5, 2.5, 18)
    k_deg = 3
    n_basis = len(knots) - k_deg - 1
    splines = [BSpline.basis_element(knots[i : i + k_deg + 2], extrapolate=False) for i in range(n_basis)]

    # 10 ridge directions w_q = (cos theta_q, sin theta_q)
    angles = np.linspace(0.0, np.pi, 10, endpoint=False)
    dirs = np.column_stack([np.cos(angles), np.sin(angles)])

    # Collocation points
    ng = 22
    g = np.linspace(0.0, 1.0, ng)
    X, Y = np.meshgrid(g, g, indexing="ij")
    pts = np.column_stack([X.ravel(), Y.ravel()])
    is_bnd = (pts[:, 0] == 0) | (pts[:, 0] == 1) | (pts[:, 1] == 0) | (pts[:, 1] == 1)

    u_exact_fn = lambda x, y: np.sin(np.pi * x) * np.sin(np.pi * y) + 0.3 * np.cos(1.5 * x + 0.8 * y)
    # -lap(u) + u = f
    u_true = u_exact_fn(pts[:, 0], pts[:, 1])
    f_rhs = (2.0 * np.pi**2 + 1.0) * np.sin(np.pi * pts[:, 0]) * np.sin(np.pi * pts[:, 1]) + 0.3 * (1.5**2 + 0.8**2 + 1.0) * np.cos(1.5 * pts[:, 0] + 0.8 * pts[:, 1])

    cols_val, cols_pde = [], []
    for wx, wy in dirs:
        s = wx * pts[:, 0] + wy * pts[:, 1]
        for sp in splines:
            v = np.nan_to_num(sp(s), nan=0.0)
            v2 = np.nan_to_num(sp.derivative(2)(s), nan=0.0)  # (wx^2 + wy^2) == 1!
            cols_val.append(v)
            cols_pde.append(-v2 + v)
    Phi = np.column_stack(cols_val)
    L_Phi = np.column_stack(cols_pde)

    w_bc = 50.0
    A_ls = np.vstack([L_Phi[~is_bnd], w_bc * Phi[is_bnd]])
    b_ls = np.concatenate([f_rhs[~is_bnd], w_bc * u_true[is_bnd]])
    c_kan = np.linalg.lstsq(A_ls, b_ls, rcond=1e-10)[0]
    u_pred = Phi @ c_kan
    rel_l2 = float(np.linalg.norm(u_pred - u_true) / np.linalg.norm(u_true))
    r2 = 1.0 - float(np.sum((u_pred - u_true) ** 2) / np.sum((u_true - u_true.mean()) ** 2))
    return {"n_kan_params": len(c_kan), "r2_score": r2, "rel_l2_err": rel_l2}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_kan_bspline_pde()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("MIT KAN B-Spline PDE Solver:", res)
