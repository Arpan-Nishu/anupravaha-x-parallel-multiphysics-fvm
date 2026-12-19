# MIT Patera Gauss-Lobatto-Legendre High-Order Spectral Element Method (SEM) Solver (`anupravaha-33-spectral-element-gll-high-order-pde`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** MIT Anthony Patera / Exascale nekRS Exponential-Accuracy Spectral Element Benchmark
- **Topics:** `spectral-element-method,gauss-lobatto-legendre,high-order-fem,nekrs,patera,scientific-computing`

## Mathematical Formulation & Worked Example
$$K_{ij}^{(e)} = \frac{2}{h_e}\sum_{q=0}^{N} w_q\,D_{qi}\,D_{qj}, \qquad M_{ij}^{(e)} = \frac{h_e}{2}\,w_i\,\delta_{ij}$$
where $\{\xi_q, w_q\}_{q=0}^N$ denote Gauss–Lobatto–Legendre (`GLL`) quadrature nodes and weights on $[-1, 1]$, $D_{qi} = \ell_i'(\xi_q)$ denotes Lagrange cardinal differentiation matrix, and co-located GLL quadrature yields an **exact diagonal mass matrix** with exponential spectral convergence $O(e^{-\alpha N})$ (Patera, 1984; Deville, Fischer & Mund, 2002). Worked example: using just $E = 2$ elements of polynomial degree $N = 10$ ($21$ total nodes), SEM solves $-u'' + \lambda u = f$ to $L_\infty < 10^{-11}$!

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
err_N4,err_N10,total_dofs_N10,spectral_gain_x
3.29392691416075e-05,3.9745984281580604e-14,21,828744582.301676
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
