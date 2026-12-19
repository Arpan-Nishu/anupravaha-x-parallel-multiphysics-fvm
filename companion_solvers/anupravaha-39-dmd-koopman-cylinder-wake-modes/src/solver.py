import csv, os
import numpy as np

def run_exact_dmd_wake_benchmark():
    nx, ny = 40, 24
    x = np.linspace(0.5, 6.0, nx)
    y = np.linspace(-1.5, 1.5, ny)
    X, Y = np.meshgrid(x, y, indexing="ij")

    st1, st2 = 0.165, 0.330  # Fundamental & 2nd harmonic Strouhal frequencies (De & Dalal square cylinder regime)
    dt = 0.12
    M = 80
    times = np.arange(M) * dt

    psi0 = np.exp(-0.15 * X) * np.exp(-1.4 * Y**2)
    mode1 = np.exp(-0.08 * X) * (Y * np.exp(-1.2 * Y**2))
    mode2 = 0.35 * np.exp(-0.12 * X) * ((1.0 - 2.0 * Y**2) * np.exp(-1.5 * Y**2))

    snaps = []
    for t in times:
        field = (
            psi0
            + mode1 * np.cos(2.0 * np.pi * st1 * t - 1.3 * X)
            + mode2 * np.sin(2.0 * np.pi * st2 * t - 2.6 * X)
        )
        snaps.append(field.ravel())
    S = np.column_stack(snaps)  # (N_space, M)

    X1, X2 = S[:, :-1], S[:, 1:]
    U, sig, Vh = np.linalg.svd(X1, full_matrices=False)
    r = 5  # mean + 2 conjugate oscillatory pairs
    Ur, Sr, Vr = U[:, :r], np.diag(sig[:r]), Vh[:r, :].conj().T
    A_tilde = Ur.conj().T @ X2 @ Vr @ np.linalg.inv(Sr)
    eigvals, W = np.linalg.eig(A_tilde)
    Phi = X2 @ Vr @ np.linalg.inv(Sr) @ W

    omega = np.log(eigvals) / dt
    pos_freqs = sorted([float(np.imag(w) / (2.0 * np.pi)) for w in omega if np.imag(w) > 1e-3])
    st1_err = abs(pos_freqs[0] - st1)
    st2_err = abs(pos_freqs[1] - st2)

    # Reconstruct full snapshot trajectory via Koopman eigenvalue powers
    b0 = np.linalg.lstsq(Phi, S[:, 0], rcond=None)[0]
    S_rec = np.real(Phi @ (b0[:, None] * (eigvals[:, None] ** np.arange(M)[None, :])))
    rec_rel_err = float(np.linalg.norm(S - S_rec) / np.linalg.norm(S))
    return {"st1_recovered": pos_freqs[0], "st1_abs_err": st1_err, "st2_abs_err": st2_err, "reconstruction_rel_err": rec_rel_err}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_exact_dmd_wake_benchmark()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys()))
        w.writeheader()
        w.writerow(res)
    print("Exact DMD Koopman Wake Extractor:", res)
