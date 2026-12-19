# Abramzon-Sirignano Convective Evaporating Droplet d^2-Law Two-Phase Spray Solver (`anupravaha-28-dispersed-droplet-d2-law-evaporation`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Dispersed Multiphase Droplet & Spray Evaporation Modeling (Prof. Amaresh Dalal Multiphase CFD Theme)
- **Topics:** `droplet-evaporation,d2-law,spray-cfd,multiphase-flow,heat-mass-transfer,ranz-marshall`

## Mathematical Formulation & Worked Example
$$\frac{d(d_p^2)}{dt} = -\frac{8\,\rho_g D_{AB}}{\rho_l}\,\ln(1 + B_M)\,\left(1 + 0.3\,\mathrm{Re}_p^{1/2}\mathrm{Sc}^{1/3}\right), \qquad B_M = \frac{Y_{F,s} - Y_{F,\infty}}{1 - Y_{F,s}}$$
where $d_p(t)$ denotes instantaneous droplet diameter, $B_M$ denotes Spalding mass-transfer number, $\mathrm{Re}_p = \rho_g |u_g - u_p| d_p / \mu_g$ denotes slip Reynolds number, and $\mathrm{Sc}$ denotes gas Schmidt number (Spalding, 1953; Abramzon & Sirignano, 1989). Worked example: in quiescent gas ($\mathrm{Re}_p = 0$), $d_p^2(t) = d_0^2 - K_{\mathrm{evap}} t$ obeys exact linearity ($R^2 = 1.0000$), while convective slip ($u_{\mathrm{slip}} = 6\,\mathrm{m\,s^{-1}}$) shortens droplet lifetime by $> 45\%$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
r2_quiescent_d2,k_evap_rel_err,lifetime_still_s,lifetime_conv_s,conv_accel_pct
1.0,1.601908882426148e-14,0.1672999999999979,0.06300000000000078,62.34309623430869
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
