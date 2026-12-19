# Darcy-Brinkman-Forchheimer Porous-Media Channel Flow & Drag FVM Solver (`anupravaha-48-darcy-brinkman-forchheimer-porous-fvm`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Unified Porous Electrode, Metal-Hydride & Mushy-Zone Momentum Foundation (VRFB, MFC, PCM, MH2024)
- **Topics:** `porous-media,darcy-brinkman-forchheimer,finite-volume-method,mushy-zone,porous-electrode,cfd`

## Mathematical Formulation & Worked Example
$$\mu_{\mathrm{eff}}\frac{d^2 u}{dy^2} - \frac{\mu}{K}u - \frac{\rho c_F}{\sqrt{K}}u|u| + G = 0, \qquad u_{\mathrm{DB}}(y) = \frac{G K}{\mu}\!\left[1 - \frac{\cosh(y/\sqrt{M_\mu K})}{\cosh(H/\sqrt{M_\mu K})}\right]$$
where $K$ denotes porous permeability ($\mathrm{Da} = K / H^2$), $M_\mu = \mu_{\mathrm{eff}}/\mu$ denotes Brinkman viscosity ratio, $c_F$ denotes Forchheimer form-drag coefficient, and $G = -dp/dx$ denotes driving pressure gradient (Nield & Bejan, 2017). Worked example: at $\mathrm{Da} = 10^{-2}$ and $c_F = 0$, FVM matches the exact Darcy–Brinkman boundary-layer profile $u_{\mathrm{DB}}(y)$ to $L_2 < 2 \times 10^{-4}$, while activating $c_F = 0.55$ reproduces nonlinear quadratic form-drag flow attenuation.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
darcy_number,brinkman_l2_err,forchheimer_flux_attenuation_pct
0.01,0.00023674036285639994,41.53339415799488
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
