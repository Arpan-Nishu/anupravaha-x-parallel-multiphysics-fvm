# Data-Driven Koopman-DMDc & Riccati LQR Active Bluff-Body Wake Vortex Suppression (`anupravaha-86-koopman-lqr-mpc-active-wake-suppression`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Closed-Loop Synthetic-Jet Wake Stabilization for Heated/Cooled Bluff Bodies (De & Dalal, 2006; Proctor et al., 2016)
- **Topics:** `active-flow-control,koopman-control,dmdc,lqr,vortex-shedding,bluff-body-wake`

## Mathematical Formulation & Worked Example
$$\mathbf{x}_{k+1} = \mathbf{A}\mathbf{x}_k + \mathbf{B}\mathbf{u}_k, \qquad \mathbf{P} = \mathbf{Q} + \mathbf{A}^{\mathsf{T}}\mathbf{P}\mathbf{A} - \mathbf{A}^{\mathsf{T}}\mathbf{P}\mathbf{B}(\mathbf{R} + \mathbf{B}^{\mathsf{T}}\mathbf{P}\mathbf{B})^{-1}\mathbf{B}^{\mathsf{T}}\mathbf{P}\mathbf{A}, \qquad \mathbf{u}_k = -\mathbf{K}_{\mathrm{LQR}}\mathbf{x}_k$$
where $[\widehat{\mathbf{A}}, \widehat{\mathbf{B}}] = \mathbf{X}'[\mathbf{X}; \boldsymbol{\Upsilon}]^\dagger$ is identified purely from actuated wake snapshots via Dynamic Mode Decomposition with Control (`DMDc`, Proctor, Brunton & Kutz, 2016) and $\mathbf{K}_{\mathrm{LQR}}$ stabilizes supercritical Hopf vortex shedding ($|\lambda_{\mathrm{open}}| = 1.04 > 1 \to |\lambda_{\mathrm{closed}}| < 0.75$). Worked example: closed-loop Koopman-LQR suppresses wake oscillation energy by $> 99\%$ in 40 steps.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
dmdc_id_err,open_loop_energy,closed_loop_energy,wake_suppression_pct
1.60688161628084e-15,35.60269163695894,6.960642515480548e-07,99.99993840139368
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
