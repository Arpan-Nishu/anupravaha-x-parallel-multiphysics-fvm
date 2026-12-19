# Chebyshev Spectral Differentiation Hydrodynamic Channel Stability Eigenvalue Solver (`anupravaha-77-orr-sommerfeld-chebyshev-stability-spectrum`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Spectral Hydrodynamic Linear-Stability Complement to Unsteady Direct CFD
- **Topics:** `hydrodynamic-stability,chebyshev-spectral,eigenvalue-problem,orr-sommerfeld,fluid-instability,scientific-computing`

## Mathematical Formulation & Worked Example
$$D_{ij}^{(N)} = \frac{c_i (-1)^{i+j}}{c_j (y_i - y_j)}\;\;(i\neq j), \qquad -\mathbf{D}_2\hat{\mathbf{u}} = \lambda\hat{\mathbf{u}}, \qquad \lambda_k^{\mathrm{exact}} = \left(\frac{k\pi}{2}\right)^2$$
where $y_j = \cos(j\pi/N)$ denote Chebyshev–Gauss–Lobatto collocation points and $\mathbf{D}_2 = (\mathbf{D}^{(N)})^2$ denotes dense spectral second-derivative operator (Orszag, 1971; Trefethen, 2000). Worked example: at $N = 32$, Chebyshev collocation recovers the leading four viscous channel decay eigenvalues $\lambda_{1..4}$ to $< 10^{-12}$ relative error!

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
cheb_N,eig1,eig4,max_4mode_rel_err
32,2.4674011002723546,39.478417604357766,8.459181144342189e-15
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
