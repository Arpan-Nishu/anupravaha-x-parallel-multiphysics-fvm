# Non-Intrusive Legendre Polynomial Chaos Expansion (PCE) & Sobol Variance UQ Engine (`anupravaha-38-polynomial-chaos-uq-sobol-thermal-cfd`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** MIT Uncertainty Quantification & Global Sensitivity Analysis for Uncertain Thermal-Fluid Properties
- **Topics:** `uncertainty-quantification,polynomial-chaos,sobol-indices,stochastic-cfd,heat-transfer,scientific-computing`

## Mathematical Formulation & Worked Example
$$Q(\boldsymbol{\xi}) \approx \sum_{|\boldsymbol{\alpha}|\le p} c_{\boldsymbol{\alpha}}\,\Psi_{\boldsymbol{\alpha}}(\boldsymbol{\xi}), \qquad \mathrm{Var}[Q] = \sum_{\boldsymbol{\alpha}\neq\mathbf{0}} c_{\boldsymbol{\alpha}}^2\,\|\Psi_{\boldsymbol{\alpha}}\|^2, \qquad S_i = \frac{\sum_{\boldsymbol{\alpha}\in\mathcal{I}_i} c_{\boldsymbol{\alpha}}^2\|\Psi_{\boldsymbol{\alpha}}\|^2}{\mathrm{Var}[Q]}$$
where $\Psi_{\boldsymbol{\alpha}}(\boldsymbol{\xi})$ denote tensor-product orthogonal Legendre polynomials of uniform random parameters $\boldsymbol{\xi}\in[-1,1]^d$, $c_{\boldsymbol{\alpha}}$ denote Gauss–Legendre spectral projection coefficients, and $S_i$ denote exact closed-form first-order Sobol indices (Xiu & Karniadakis, 2002; Sudret, 2008). Worked example: using just $5\times 5 = 25$ deterministic evaluations of an uncertain convective-conductive fin, PCE matches $40{,}000$-sample Monte Carlo mean and standard deviation within $0.2\%$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
mean_pce_W,std_pce_W,std_vs_mc_rel_err,sobol_S_k,sobol_S_h
22.326672943477448,5.7641280669846315,0.0008573206029428867,0.011684109186233232,0.9859850069111675
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
