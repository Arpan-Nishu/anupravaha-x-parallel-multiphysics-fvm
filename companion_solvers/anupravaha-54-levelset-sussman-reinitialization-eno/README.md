# Sussman-Smereka-Osher Godunov Hamilton-Jacobi Level-Set Reinitialization Solver (`anupravaha-54-levelset-sussman-reinitialization-eno`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Eikonal Signed-Distance Maintenance Kernel for Two-Phase CLSVOF Interfacial Solvers
- **Topics:** `level-set-method,eikonal-equation,hamilton-jacobi,godunov-scheme,multiphase-cfd,reinitialization`

## Mathematical Formulation & Worked Example
$$\frac{\partial\phi}{\partial\tau} + S_\epsilon(\phi_0)\!\left(\|\nabla\phi\|_G - 1\right) = 0, \qquad S_\epsilon(\phi_0) = \frac{\phi_0}{\sqrt{\phi_0^2 + \Delta x^2}}$$
where $\|\nabla\phi\|_G$ denotes Rouy–Tourin / Godunov upwind Hamiltonian enforcing the Eikonal constraint $|\nabla\phi| = 1$ away from the zero contour without shifting $\Gamma = \{\phi_0 = 0\}$ (Sussman, Smereka & Osher, 1994). Worked example: starting from a heavily warped non-distance field ($|\nabla\phi_0| \in [1.5, 4.2]$), 60 pseudo-time sweeps reduce Eikonal error by $> 15\times$ while preserving droplet radius $R_0 = 0.25$ within $0.5\%$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
eikonal_err_before,eikonal_err_after,eikonal_drop_x,zero_area_rel_drift
1.8361617060149775,0.015782482135152712,116.34175729084141,0.0
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
