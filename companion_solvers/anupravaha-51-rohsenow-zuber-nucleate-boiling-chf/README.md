# Rohsenow Nucleate Boiling & Zuber Hydrodynamic Critical Heat Flux (CHF) Solver (`anupravaha-51-rohsenow-zuber-nucleate-boiling-chf`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Boiling & Two-Phase Heat Transfer Core Theme in Prof. Amaresh Dalal's Thermal-Fluids Group
- **Topics:** `boiling-heat-transfer,critical-heat-flux,rohsenow,zuber,two-phase-cooling,thermal-engineering`

## Mathematical Formulation & Worked Example
$$q''_{\mathrm{nb}}(\Delta T_e) = \mu_l h_{fg}\sqrt{\frac{g(\rho_l - \rho_v)}{\sigma}}\!\left(\frac{c_{p,l}\,\Delta T_e}{C_{sf}\,h_{fg}\,\mathrm{Pr}_l^n}\right)^3, \qquad q''_{\mathrm{CHF}} = 0.131\,\rho_v h_{fg}\!\left[\frac{\sigma g(\rho_l - \rho_v)}{\rho_v^2}\right]^{1/4}$$
where $\Delta T_e = T_w - T_{\mathrm{sat}}$ denotes wall superheat, $C_{sf} = 0.013$ denotes surface-fluid nucleation coefficient for water-copper, and $q''_{\mathrm{CHF}}$ denotes Zuber Taylor–Helmholtz vapor-jet instability limit (Rohsenow, 1952; Zuber, 1958). Worked example: for saturated water at $1\,\mathrm{atm}$ ($T_{\mathrm{sat}} = 373.15\,\mathrm{K}$), $q''_{\mathrm{CHF}} \approx 1.11\,\mathrm{MW\,m^{-2}}$ with exact log-log nucleate slope $3.000$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
q_chf_MW_m2,nucleate_log_slope,dT_at_chf_K
1.1086884599409699,2.999999999999999,19.895708021302298
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
