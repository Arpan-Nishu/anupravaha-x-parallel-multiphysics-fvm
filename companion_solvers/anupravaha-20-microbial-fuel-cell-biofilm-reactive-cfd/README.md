# Microbial Fuel Cell (MFC) Coupled Wastewater Flow & Nernst-Monod Biofilm Reactive FVM Solver (`anupravaha-20-microbial-fuel-cell-biofilm-reactive-cfd`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Prof. Amaresh Dalal's DST-GITA India-Taiwan Grant (2018-2021): Development of Microbial Fuel Cells & Bio-Energy Reactor Modeling
- **Topics:** `microbial-fuel-cell,bioelectrochemistry,reactive-transport,wastewater-treatment,cfd`

## Mathematical Formulation & Worked Example
$$u(y)\frac{\partial S}{\partial x} = D_S\frac{\partial^2 S}{\partial y^2}, \qquad j_{\mathrm{bio}} = n_e F\,q_{\max} X_f L_f \left(\frac{S_w}{K_S + S_w}\right)\!\left(\frac{1}{1 + \exp\!\left(-\frac{F}{R_g T}\eta_a\right)}\right)$$
where $S(x,y)$ denotes acetate Chemical Oxygen Demand (COD) substrate concentration ($\mathrm{mol\,m^{-3}}$) transported through the anode flow channel, $D_S$ denotes substrate diffusivity ($\mathrm{m^2\,s^{-1}}$), $X_f L_f$ denotes electroactive *Geobacter* biofilm areal biomass ($\mathrm{g\,m^{-2}}$), $K_S$ denotes half-saturation Monod constant, and $\eta_a = E_{\mathrm{anode}} - E_{K_A}$ denotes anode overpotential in Kato Marcus, Torres, and Rittmann's (2007) Nernst-Monod bio-anode kinetics (Dalal DST-GITA MFC project, 2018). Worked example: at $\eta_a = +0.12\,\mathrm{V}$ ($T = 303\,\mathrm{K}$), the Nernst factor reaches $1/(1 + e^{-4.59}) = 0.990$, driving mass-transfer-coupled current generation and COD wastewater removal along the reactor.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
u_mean_m_s,avg_current_density_A_m2,cod_removal_pct
0.0008,7.925299096066371,15.392691808064187
0.0025,10.998541297610192,6.835715527412262
0.006,13.44708213397314,3.4822961841893973
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
