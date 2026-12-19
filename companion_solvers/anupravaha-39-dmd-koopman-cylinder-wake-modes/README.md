# Exact Dynamic Mode Decomposition (DMD) & Koopman Bluff-Body Wake Mode Extractor (`anupravaha-39-dmd-koopman-cylinder-wake-modes`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Operator-Theoretic Vortex-Shedding Strouhal Decomposition for Bluff-Body Wakes (De & Dalal, 2006; Schmid, 2010)
- **Topics:** `dynamic-mode-decomposition,koopman-operator,vortex-shedding,bluff-body-wake,reduced-order-modeling,cfd`

## Mathematical Formulation & Worked Example
$$\mathbf{X}_1 = \mathbf{U}_r\boldsymbol{\Sigma}_r\mathbf{V}_r^*, \qquad \widetilde{\mathbf{A}} = \mathbf{U}_r^*\mathbf{X}_2\mathbf{V}_r\boldsymbol{\Sigma}_r^{-1}, \qquad \widetilde{\mathbf{A}}\mathbf{W} = \mathbf{W}\boldsymbol{\Lambda}, \qquad \omega_k = \frac{\ln \mu_k}{\Delta t}$$
where $\mathbf{X}_1, \mathbf{X}_2$ denote time-shifted CFD wake snapshot matrices, $\widetilde{\mathbf{A}}$ denotes rank-$r$ projected Koopman linear operator, and $\mathrm{Im}(\omega_k)/(2\pi)$ yields continuous-time Strouhal shedding frequencies directly from flow snapshots (Schmid, 2010; Rowley et al., 2009). Worked example: from $M = 80$ snapshots of a two-harmonic Kármán cylinder wake ($\mathrm{St}_1 = 0.165$, $\mathrm{St}_2 = 0.330$), exact SVD-DMD recovers the fundamental Strouhal frequency to $< 10^{-12}$ error.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
st1_recovered,st1_abs_err,st2_abs_err,reconstruction_rel_err
0.16500000000000006,5.551115123125783e-17,2.220446049250313e-15,1.7987329659160903e-14
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
