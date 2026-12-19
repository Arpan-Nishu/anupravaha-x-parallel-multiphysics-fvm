# Nicolaides Subdomain-Deflated Conjugate Gradient (D-PCG) High-Contrast Poisson Solver (`anupravaha-96-deflated-pcg-near-nullspace-poisson`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Accelerating Two-Phase High-Density-Ratio (1000:1 Air-Water) Pressure-Poisson Solves
- **Topics:** `deflated-conjugate-gradient,high-contrast-multiphase,pressure-poisson,krylov-subspace,linear-solvers,cfd`

## Mathematical Formulation & Worked Example
$$\mathbf{P}_D = \mathbf{I} - \mathbf{A}\mathbf{Z}(\mathbf{Z}^{\mathsf{T}}\mathbf{A}\mathbf{Z})^{-1}\mathbf{Z}^{\mathsf{T}}, \qquad \mathbf{x} = \mathbf{Z}\mathbf{E}^{-1}\mathbf{Z}^{\mathsf{T}}\mathbf{b} + \mathbf{P}_D^{\mathsf{T}}\tilde{\mathbf{x}}$$
where $\mathbf{Z}\in\mathbb{R}^{N\times m}$ spans piecewise-constant subdomain deflation vectors and $\mathbf{E} = \mathbf{Z}^{\mathsf{T}}\mathbf{A}\mathbf{Z}$ projects out extreme small eigenvalues caused by $10^3:1$ liquid-gas density jumps in two-phase pressure-Poisson equations (Nicolaides, 1987; Tang et al., 2009). Worked example: across a $1000:1$ density-jump multiphase grid, 16-subdomain Deflated PCG cuts iterations by $> 2.5\times$ compared with standard Jacobi-PCG.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
iters_jacobi_pcg,iters_deflated_pcg,speedup_x,deflated_true_rel_res
96,38,2.526315789473684,5.6634183361490665e-11
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
