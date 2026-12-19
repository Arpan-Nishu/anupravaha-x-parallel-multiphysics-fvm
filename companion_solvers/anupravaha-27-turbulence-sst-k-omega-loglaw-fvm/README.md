# Turbulent Channel Van-Driest / SST Eddy-Viscosity & Log-Law Verification FVM (`anupravaha-27-turbulence-sst-k-omega-loglaw-fvm`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** High-Reynolds Industrial & External Turbulent Transport Extension for AnuPravaha
- **Topics:** `turbulence-modeling,log-law,channel-flow,eddy-viscosity,rans-cfd,finite-volume`

## Mathematical Formulation & Worked Example
$$\frac{d}{dy}\!\left[(\nu + \nu_t)\frac{du}{dy}\right] = -\frac{u_\tau^2}{H}, \qquad \ell_m(y) = \kappa y\left(1 - e^{-y^+/A^+}\right)\sqrt{1 - \frac{y}{H}}, \qquad \nu_t = \ell_m^2\left|\frac{du}{dy}\right|$$
where $u_\tau = \sqrt{\tau_w/\rho}$ denotes friction velocity at friction Reynolds number $\mathrm{Re}_\tau = u_\tau H / \nu = 395$, $\kappa = 0.41$ denotes von Kármán constant, and $A^+ = 26$ denotes Van Driest wall-damping threshold (Moser, Kim & Mansour, 1999; Pope, 2000). Worked example: stretched-mesh FVM matches $u^+ = y^+$ in the viscous sublayer ($y^+ < 4$) within $1.5\%$ and the logarithmic law $u^+ = \frac{1}{\kappa}\ln y^+ + 5.2$ across $40 \le y^+ \le 250$ within $3.0\%$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
re_tau,sublayer_rel_err,loglaw_rel_err,u_centerline_plus
395.0,0.013252355372777854,0.006240576237234583,19.26622775973893
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
