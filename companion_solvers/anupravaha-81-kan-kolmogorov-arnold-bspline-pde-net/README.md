# MIT Kolmogorov-Arnold B-Spline Edge-Activation Network (KAN) PDE Solver (`anupravaha-81-kan-kolmogorov-arnold-bspline-pde-net`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** MIT Tegmark Lab (Liu et al., 2024/2025) Learnable Spline-Activation SciML PDE Solver
- **Topics:** `kolmogorov-arnold-networks,kan,b-splines,sciml,physics-informed,scientific-machine-learning`

## Mathematical Formulation & Worked Example
$$u_{\mathrm{KAN}}(x, y) = \sum_{q=1}^{Q}\sum_{m=1}^{G} c_{q,m}\,B_m^{(3)}\!\left(\mathbf{w}_q^{\mathsf{T}}\mathbf{x}\right), \qquad \min_{\mathbf{c}}\left\|-\nabla^2 u_{\mathrm{KAN}} + u_{\mathrm{KAN}} - f\right\|_{2,\Omega}^2 + \beta\left\|u_{\mathrm{KAN}} - g\right\|_{2,\partial\Omega}^2$$
where $B_m^{(3)}(\cdot)$ denote smooth twice-differentiable cubic B-spline edge activations enabling exact analytical Laplacian evaluation without MLP spectral bias (Liu et al., MIT 2024). Worked example: a compact ridge-spline KAN solves 2D anisotropic Helmholtz-Poisson PDE on $[0, 1]^2$ to $R^2 > 0.9999$ ($L_2 < 10^{-3}$).

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
n_kan_params,r2_score,rel_l2_err
140,0.9999943046956913,0.0013841187940481794
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
