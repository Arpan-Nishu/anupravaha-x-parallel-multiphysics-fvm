# Poisson-Boltzmann Electric-Double-Layer & Electroosmotic Microchannel FVM Solver (`anupravaha-47-poisson-boltzmann-electroosmotic-flow`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Electrokinetic Microfluidic Transport Complement to Prof. Dalal's EHD & Microfluidics Research
- **Topics:** `electroosmotic-flow,electric-double-layer,poisson-boltzmann,microfluidics,electrokinetics,fvm`

## Mathematical Formulation & Worked Example
$$\frac{d^2\psi}{dy^2} = \kappa_D^2\psi, \qquad \mu\frac{d^2 u}{dy^2} + \rho_e(y)E_x = 0 \implies \frac{u(y)}{u_{\mathrm{HS}}} = 1 - \frac{\cosh(\kappa_D y)}{\cosh(\kappa_D H)}, \qquad u_{\mathrm{HS}} = -\frac{\varepsilon\zeta E_x}{\mu}$$
where $\psi(y)$ denotes Electric Double Layer (`EDL`) potential with wall zeta potential $\zeta$ at $y = \pm H$, $\kappa_D^{-1}$ denotes Debye screening length, and $u_{\mathrm{HS}}$ denotes Helmholtz–Smoluchowski electroosmotic plug velocity (Probstein, 1994; Kirby, 2010). Worked example: on a wall-clustered FVM mesh at $\kappa_D H = 18$, coupled Poisson–Boltzmann + Stokes momentum matches the exact thin-EDL plug-flow profile to $L_2 < 4 \times 10^{-4}$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
kappa_H,psi_l2_err,u_eof_l2_err,u_center_over_uHS
18.0,2.0993358695079634e-05,2.099335869567381e-05,0.9999999613018808
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
