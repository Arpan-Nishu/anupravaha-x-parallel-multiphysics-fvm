# Ensemble Kalman Inversion (EKI) Sparse-Sensor Thermal CFD Data Assimilation (`anupravaha-37-ensemble-kalman-inversion-cfd-da`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** MIT-Caltech Derivative-Free Bayesian Inverse CFD & Digital-Twin Sensor Assimilation (Iglesias et al., 2013)
- **Topics:** `data-assimilation,ensemble-kalman-inversion,inverse-problems,digital-twin,thermal-cfd,uncertainty-quantification`

## Mathematical Formulation & Worked Example
$$\mathbf{u}_{n+1}^{(j)} = \mathbf{u}_n^{(j)} + \mathbf{C}_{ug}^{(n)}\!\left(\mathbf{C}_{gg}^{(n)} + \boldsymbol{\Gamma}_{\mathrm{obs}}\right)^{-1}\!\left(\mathbf{y} + \boldsymbol{\eta}_n^{(j)} - \mathcal{G}(\mathbf{u}_n^{(j)})\right)$$
where $\{\mathbf{u}_n^{(j)}\}_{j=1}^J$ denotes ensemble of unknown CFD boundary/source parameters, $\mathcal{G}(\mathbf{u})$ denotes black-box forward FVM observation operator, and $\mathbf{C}_{ug}^{(n)}, \mathbf{C}_{gg}^{(n)}$ denote empirical cross- and output-covariances requiring **zero adjoint code** (Iglesias, Law & Stuart, 2013). Worked example: assimilating 10 noisy thermocouple readings reconstructs 4 unknown heater power zones to $< 1.8\%$ posterior mean error in 7 ensemble iterations.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
err_prior_rel,err_posterior_rel,error_drop_x
0.35608765816783505,0.008039345552324651,44.293115136078335
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
