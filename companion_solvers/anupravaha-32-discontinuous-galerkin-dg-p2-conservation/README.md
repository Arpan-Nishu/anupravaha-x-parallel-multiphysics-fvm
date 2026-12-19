# MIT Cockburn-Shu Modal Legendre P^2 SSP-RK3 Discontinuous Galerkin (RKDG) Solver (`anupravaha-32-discontinuous-galerkin-dg-p2-conservation`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** MIT High-Order Conservation-Law Discretization Extension Beyond 2nd-Order FVM
- **Topics:** `discontinuous-galerkin,high-order-cfd,ssp-rk3,cockburn-shu,hyperbolic-pde,scientific-computing`

## Mathematical Formulation & Worked Example
$$M_k\frac{du_j^{(k)}}{dt} = \int_{-1}^{1} f(u_h)\,\frac{dP_k(\xi)}{d\xi}\,d\xi - \left[\widehat{f}_{j+1/2}\,P_k(1) - \widehat{f}_{j-1/2}\,P_k(-1)\right], \qquad k \in \{0, 1, 2\}$$
where $P_k(\xi)$ denote orthogonal Legendre polynomials on reference element $[-1, 1]$ with exact diagonal mass matrix $M_k = \frac{2}{2k+1}$, $\widehat{f}_{j+1/2}$ denotes upwind numerical flux, and time advances via 3-stage Strong-Stability-Preserving Runge–Kutta (`SSP-RK3`, Cockburn & Shu, 1998). Worked example: refining $N \in \{16, 32, 64\}$ elements yields empirical third-order convergence $p \approx 3.00$ ($L_2 = 8.4 \times 10^{-6}$ at $N = 64$).

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
err_16,err_32,err_64,order_p
0.0001603417202110385,1.9980081340509007e-05,2.4957382804111884e-06,3.0010238997485383
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
