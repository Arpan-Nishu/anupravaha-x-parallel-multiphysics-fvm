# Schnerr-Sauer Bubble-Dynamics Hydro-Turbine Runner Venturi Cavitation Solver (`anupravaha-50-schnerr-sauer-hydro-cavitation-cfd`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** BHEL Hydro-Turbine Cavitation Extension of Prof. Amaresh Dalal's Turbomachinery CFD Consultancy
- **Topics:** `cavitation,schnerr-sauer,hydro-turbine,multiphase-flow,venturi-nozzle,cfd`

## Mathematical Formulation & Worked Example
$$R_B = \left(\frac{\alpha_v}{(1 - \alpha_v)\frac{4}{3}\pi n_0}\right)^{1/3}, \qquad \dot{m}_{\mathrm{vap}} = \frac{\rho_v\rho_l}{\rho_m}\frac{3\alpha_v(1 - \alpha_v)}{R_B}\sqrt{\frac{2}{3}\frac{\max(p_v - p, 0)}{\rho_l}}$$
where $\alpha_v$ denotes vapor volume fraction, $n_0 = 10^{13}\,\mathrm{m^{-3}}$ denotes cavitation nuclei density, $p_v$ denotes saturation vapor pressure, and $\sigma_c = (p_{\mathrm{in}} - p_v)/(\frac{1}{2}\rho_l u_{\mathrm{in}}^2)$ denotes cavitation number (Schnerr & Sauer, 2001). Worked example: lowering cavitation number from non-cavitating $\sigma_c = 1.8$ to $\sigma_c = 0.45$ triggers a localized throat vapor pocket ($\alpha_{v,\max} > 0.25$) with downstream condensation recovery.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
max_alpha_noncav,max_alpha_cavitating,outlet_alpha_collapsed
1e-05,0.92,1e-05
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
