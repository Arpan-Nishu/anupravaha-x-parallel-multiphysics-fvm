import csv, os
import numpy as np

def solve_dbf_channel(Da=0.01, cF=0.0, Re_G=40.0):
    # Nondimensional on [-1, 1]: u'' - (1/Da)*u - (cF * Re_G / sqrt(Da))*u|u| + 1/Da = 0
    ny = 200
    dy = 2.0 / ny
    yc = -1.0 + (np.arange(ny) + 0.5) * dy
    u = np.ones(ny) * 0.5

    for _ in range(45):
        # Picard-Newton linearized tridiagonal FVM
        A = np.zeros((ny, ny))
        b = np.full(ny, (1.0 / Da) * dy)
        beta_F = cF * Re_G / np.sqrt(Da)
        for i in range(ny):
            # Newton linearization of beta_F * u^2 -> 2*beta_F*u_old * u - beta_F*u_old^2
            A[i, i] += ((1.0 / Da) + 2.0 * beta_F * abs(u[i])) * dy
            b[i] += beta_F * (u[i] ** 2) * dy
            gs = (2.0 / dy) if i == 0 else (1.0 / dy)
            A[i, i] += gs
            if i > 0:
                A[i, i - 1] -= gs
            gn = (2.0 / dy) if i == ny - 1 else (1.0 / dy)
            A[i, i] += gn
            if i < ny - 1:
                A[i, i + 1] -= gn
        u = np.linalg.solve(A, b)
    return yc, u

def run_dbf_benchmark():
    Da = 0.01
    yc, u_db = solve_dbf_channel(Da=Da, cF=0.0)
    u_ex = 1.0 - np.cosh(yc / np.sqrt(Da)) / np.cosh(1.0 / np.sqrt(Da))
    db_l2 = float(np.sqrt(np.mean((u_db - u_ex) ** 2)))

    _, u_forch = solve_dbf_channel(Da=Da, cF=0.55, Re_G=25.0)
    attenuation_pct = 100.0 * (float(np.mean(u_db)) - float(np.mean(u_forch))) / float(np.mean(u_db))
    return {"darcy_number": Da, "brinkman_l2_err": db_l2, "forchheimer_flux_attenuation_pct": attenuation_pct}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_dbf_benchmark()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("Darcy-Brinkman-Forchheimer Porous FVM:", res)
