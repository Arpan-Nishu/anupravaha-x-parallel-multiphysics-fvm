import csv, os
import numpy as np

def run_volumetric_solar_receiver():
    L, nx = 0.035, 70
    dx = L / nx
    I0, beta = 6.5e5, 140.0  # 650 suns, SiC ceramic foam
    ks, hv = 4.5, 8.5e4
    mdot_cp = 920.0  # W/(m^2 K)
    Tf_in = 320.0

    xf = np.linspace(0.0, L, nx + 1)
    # Exact conservative cell solar absorption: I(xf[i]) - I(xf[i+1])
    q_cell = I0 * (np.exp(-beta * xf[:-1]) - np.exp(-beta * xf[1:]))  # W/m^2 per cell
    q_absorbed_total = float(np.sum(q_cell))

    # Coupled 2*nx linear system for [Ts_0..Ts_{nx-1}, Tf_0..Tf_{nx-1}] with insulated solid faces
    A = np.zeros((2 * nx, 2 * nx))
    b = np.zeros(2 * nx)
    for i in range(nx):
        # Solid energy row i
        A[i, i] += hv * dx
        A[i, nx + i] -= hv * dx
        b[i] = q_cell[i]
        if i > 0:
            g = ks / dx; A[i, i] += g; A[i, i - 1] -= g
        if i < nx - 1:
            g = ks / dx; A[i, i] += g; A[i, i + 1] -= g
        # Fluid upwind energy row nx + i: mdot_cp * (Tf_i - Tf_{i-1}) = hv * dx * (Ts_i - Tf_i)
        r = nx + i
        A[r, r] = mdot_cp + hv * dx
        A[r, i] = -hv * dx
        if i == 0:
            b[r] = mdot_cp * Tf_in
        else:
            A[r, r - 1] = -mdot_cp

    sol = np.linalg.solve(A, b)
    Ts, Tf = sol[:nx], sol[nx:]
    q_air_gain = float(mdot_cp * (Tf[-1] - Tf_in))
    return {
        "q_absorbed_W_m2": q_absorbed_total,
        "Tf_outlet_K": float(Tf[-1]),
        "Ts_front_K": float(Ts[0]),
        "energy_closure_rel_err": abs(q_air_gain - q_absorbed_total) / q_absorbed_total,
    }

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    res = run_volumetric_solar_receiver()
    with open("results/benchmark_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res.keys())); w.writeheader(); w.writerow(res)
    print("Volumetric Solar Receiver LTNE:", res)
