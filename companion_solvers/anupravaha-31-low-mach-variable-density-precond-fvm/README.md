# Turkel Low-Mach Acoustic Preconditioning & Non-Boussinesq Variable-Density FVM (`anupravaha-31-low-mach-variable-density-precond-fvm`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Unified All-Speed & Large-Temperature-Ratio Thermal Convection Extension for AnuPravaha
- **Topics:** `low-mach-preconditioning,all-speed-cfd,variable-density,acoustic-stiffness,turkel,fvm`

## Mathematical Formulation & Worked Example
$$\boldsymbol{\Gamma}^{-1}\mathbf{A}_{\mathrm{Euler}} = \begin{pmatrix} u & \rho\,\beta_M^2 \\ 1/\rho & u \end{pmatrix}, \qquad \lambda_{\pm} = \frac{1}{2}\!\left[(1 + M_r^2)u \pm \sqrt{(1 - M_r^2)^2 u^2 + 4\beta_M^2}\right], \qquad \kappa_{\mathrm{pre}} = \frac{\max|\lambda|}{\min|\lambda|}$$
where $\beta_M^2 = M_r^2 c^2$ scales artificial acoustic speed to convective speed $M_r c \approx u$, collapsing acoustic eigenvalue stiffness from $\kappa_{\mathrm{raw}} = (1 + M)/M \sim 10^3$ down to $\kappa_{\mathrm{pre}} = (\sqrt{5}+1)/(\sqrt{5}-1) \approx 2.618$ as $M \to 0$ (Turkel, 1987; Weiss & Smith, 1995). Worked example: at $M = 10^{-3}$, Turkel preconditioning cuts spectral condition number by $382\times$ while non-Boussinesq Gay-Lussac channel heating ($\Delta T / T_0 = 1.0$) verifies exact $\rho(x) u(x) = \dot{m}$ continuity.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
mach,cond_unpreconditioned,cond_turkel_preconditioned,stiffness_reduction_x,non_boussinesq_mass_err
0.001,1000.9999999999999,2.618037501214953,382.34746428783615,4.162792518204178e-16
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
