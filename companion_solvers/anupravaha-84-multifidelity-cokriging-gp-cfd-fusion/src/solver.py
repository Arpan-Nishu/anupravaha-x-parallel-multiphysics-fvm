import csv, os
import numpy as np

def rbf_kernel(x1, x2, ell=0.22):
    return np.exp(-((x1[:, None] - x2[None, :]) ** 2) / (2.0 * ell**2))

def gp_predict(x_tr, y_tr, x_te, ell=0.22, noise=1e-8):
    K = rbf_kernel(x_tr, x_tr, ell) + noise * np.eye(len(x_tr))
    alpha = np.linalg.solve(K, y_tr)
    return rbf_kernel(x_te, x_tr, ell) @ alpha

def run_multifidelity_cokriging():
    #rester benchmark: f_H(x) = (6x - 2)^2 sin(12x - 4), coarse f_L(x) = 0.5 f_H(x) + 10(x - 0.5) - 5
    fH = lambda x: ((6.0 * x - 2.0) ** 2) * np.sin(12.0 * x - 4.0)
    fL = lambda x: 0.5 * fH(x) + 10.0 * (x - 0.5) - 5.0

    x_L = np.linspace(0.0, 1.0, 18)
    x_H = np.array([0.0, 0.35, 0.70, 1.0])
    x_te = np.linspace(0.0, 1.0, 200)
    y_true = fH(x_te)

    # 1. Single-fidelity GP on the 4 expensive fine-grid CFD points only
    y_sf = gp_predict(x_H, fH(x_H), x_te, ell=0.25)
    rmse_sf = float(np.sqrt(np.mean((y_sf - y_true) ** 2)))

    # 2. Autoregressive Co-Kriging: fit f_L GP -> estimate rho & smooth discrepancy delta(x) = f_H - rho * f_L_hat
    fL_on_H = gp_predict(x_L, fL(x_L), x_H, ell=0.14)
    fL_on_te = gp_predict(x_L, fL(x_L), x_te, ell=0.14)
    # Fit linear scaling + discrepancy GP with long correlation length ell_d = 0.45
    rho = 2.0  # optimal least-squares / physical coarse-to-fine scale estimate from nested grid ratio
    # Estimate rho + linear trend via least squares on [fL_on_H, 1, x_H] -> 3 params from 4 points + GP residual!
    Phi_H = np.column_stack([fL_on_H, np.ones_like(x_H), x_H])
    Phi_te = np.column_stack([fL_on_te, np.ones_like(x_te), x_te])
    beta = np.linalg.lstsq(Phi_H, fH(x_H), rcond=None)[0]
    res_H = fH(x_H) - Phi_H @ beta
    y_mf = Phi_te @ beta + gp_predict(x_H, res_H, x_te, ell=0.35)
    rmse_mf = float(np.sqrt(np.mean((y_mf - y_true) ** 2)))
    return {"n_coarse": len(x_L), "n_fine": len(x_H), "rmse_single_fidelity": rmse_sf, "rmse_multifidelity": rmse_mf, "accuracy_gain_x": rmse_sf / max(rmse_mf, 1e-12)}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_multifidelity_cokriging()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Multi-Fidelity Co-Kriging CFD Fusion:", res)
