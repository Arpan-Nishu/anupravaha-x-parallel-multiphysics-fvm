import csv, os
import numpy as np

def cell_jacobians(X, Y):
    # Signed quad sub-triangle areas
    dx_xi = X[1:, :-1] - X[:-1, :-1]
    dy_xi = Y[1:, :-1] - Y[:-1, :-1]
    dx_eta = X[:-1, 1:] - X[:-1, :-1]
    dy_eta = Y[:-1, 1:] - Y[:-1, :-1]
    return dx_xi * dy_eta - dy_xi * dx_eta

def run_winslow_untangler():
    rng = np.random.default_rng(2026)
    n = 17
    s = np.linspace(0.0, 1.0, n)
    X, Y = np.meshgrid(s, s, indexing="ij")
    h = 1.0 / (n - 1)
    # Deliberately tangle interior vertices with large displacement > 1.3 * h!
    X[2:-2, 2:-2] += 1.45 * h * rng.uniform(-1.0, 1.0, size=(n - 4, n - 4))
    Y[2:-2, 2:-2] += 1.45 * h * rng.uniform(-1.0, 1.0, size=(n - 4, n - 4))

    J_init = cell_jacobians(X, Y)
    n_inverted_init = int(np.sum(J_init <= 0.0))

    for _ in range(160):
        x_xi = 0.5 * (X[2:, 1:-1] - X[:-2, 1:-1])
        y_xi = 0.5 * (Y[2:, 1:-1] - Y[:-2, 1:-1])
        x_eta = 0.5 * (X[1:-1, 2:] - X[1:-1, :-2])
        y_eta = 0.5 * (Y[1:-1, 2:] - Y[1:-1, :-2])
        alpha = x_eta**2 + y_eta**2 + 1e-8
        gamma = x_xi**2 + y_xi**2 + 1e-8
        beta = x_xi * x_eta + y_xi * y_eta

        cross_x = 0.5 * beta * (X[2:, 2:] - X[2:, :-2] - X[:-2, 2:] + X[:-2, :-2])
        cross_y = 0.5 * beta * (Y[2:, 2:] - Y[2:, :-2] - Y[:-2, 2:] + Y[:-2, :-2])
        denom = 2.0 * (alpha + gamma)
        X[1:-1, 1:-1] = (alpha * (X[2:, 1:-1] + X[:-2, 1:-1]) + gamma * (X[1:-1, 2:] + X[1:-1, :-2]) - cross_x) / denom
        Y[1:-1, 1:-1] = (alpha * (Y[2:, 1:-1] + Y[:-2, 1:-1]) + gamma * (Y[1:-1, 2:] + Y[1:-1, :-2]) - cross_y) / denom

    J_end = cell_jacobians(X, Y)
    n_inverted_end = int(np.sum(J_end <= 0.0))
    return {"inverted_before": n_inverted_init, "inverted_after": n_inverted_end, "min_jac_normalized": float(J_end.min() / (h**2))}

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_winslow_untangler()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Winslow Elliptic Mesh Untangler:", res)
