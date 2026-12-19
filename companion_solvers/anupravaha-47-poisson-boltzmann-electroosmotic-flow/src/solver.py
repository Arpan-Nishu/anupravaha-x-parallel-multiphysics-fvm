import csv, os
import numpy as np

def run_electroosmotic_edl_fvm():
    H = 1.0
    kappa_H = 18.0
    ny = 120
    # Wall-clustered symmetric mesh on [-H, H]
    s = np.linspace(-1.0, 1.0, ny + 1)
    g = 2.4
    yf = H * np.tanh(g * s) / np.tanh(g)
    yc = 0.5 * (yf[:-1] + yf[1:])
    dy = yf[1:] - yf[:-1]

    # 1. Solve FVM Debye-Huckel EDL equation: -psi'' + kappa^2 * psi = 0, psi(-H) = psi(+H) = 1.0 (normalized by zeta)
    A = np.zeros((ny, ny))
    b = np.zeros(ny)
    for i in range(ny):
        A[i, i] += (kappa_H**2) * dy[i]
        if i == 0:
            gs = 1.0 / (yc[0] - (-H))
            A[i, i] += gs
            b[i] += gs * 1.0
        else:
            gs = 1.0 / (yc[i] - yc[i - 1])
            A[i, i] += gs
            A[i, i - 1] -= gs
        if i == ny - 1:
            gn = 1.0 / (H - yc[-1])
            A[i, i] += gn
            b[i] += gn * 1.0
        else:
            gn = 1.0 / (yc[i + 1] - yc[i])
            A[i, i] += gn
            A[i, i + 1] -= gn
    psi = np.linalg.solve(A, b)

    # 2. Solve FVM Stokes electroosmotic momentum: -u'' = -psi'' = -kappa^2 * psi (normalized by u_HS = -eps*zeta*Ex/mu) -> -u'' = kappa^2 * psi?
    # Check: u/u_HS = 1 - psi => -(u/u_HS)'' = psi'' = kappa^2 * psi with u(+-H) = 0!
    M = np.zeros((ny, ny))
    rhs_u = (kappa_H**2) * psi * dy
    for i in range(ny):
        gs = 1.0 / (yc[i] - (-H if i == 0 else yc[i - 1]))
        M[i, i] += gs
        if i > 0:
            M[i, i - 1] -= gs
        gn = 1.0 / ((H if i == ny - 1 else yc[i + 1]) - yc[i])
        M[i, i] += gn
        if i < ny - 1:
            M[i, i + 1] -= gn
    u_norm = np.linalg.solve(M, rhs_u)

    psi_ex = np.cosh(kappa_H * yc) / np.cosh(kappa_H * H)
    u_ex = 1.0 - psi_ex
    psi_l2 = float(np.sqrt(np.sum(dy * (psi - psi_ex) ** 2) / (2 * H)))
    u_l2 = float(np.sqrt(np.sum(dy * (u_norm - u_ex) ** 2) / (2 * H)))
    return {"kappa_H": kappa_H, "psi_l2_err": psi_l2, "u_eof_l2_err": u_l2, "u_center_over_uHS": float(u_norm[ny // 2])}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_electroosmotic_edl_fvm()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("Poisson-Boltzmann Electroosmotic Flow:", res)
