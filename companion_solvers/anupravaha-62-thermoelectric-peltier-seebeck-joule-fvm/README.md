# Thermoelectric Cooler (TEC) Coupled Peltier-Seebeck-Joule Domenicali FVM Solver (`anupravaha-62-thermoelectric-peltier-seebeck-joule-fvm`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Solid-State Active Electronics & Battery Hybrid Cooling Extension
- **Topics:** `thermoelectrics,peltier-cooler,seebeck-effect,joule-heating,thermal-management,fvm`

## Mathematical Formulation & Worked Example
$$k\frac{d^2 T}{dx^2} + \rho_e J_e^2 = 0, \qquad q_c = S T_c I - \frac{1}{2}I^2 R_e - K_{\mathrm{th}}(T_h - T_c), \qquad \Delta T_{\max} = \frac{1}{2}Z T_c^2, \quad Z = \frac{S^2}{\rho_e k}$$
where $S$ denotes Seebeck coefficient, $\rho_e$ denotes electrical resistivity, $k$ denotes thermal conductivity, and $Z$ denotes thermoelectric figure-of-merit parameter (Goldsmid, 2010). Worked example: for $\mathrm{Bi_2Te_3}$ ($ZT_{300} = 0.85$), FVM temperature distribution with Robin Peltier cold junction at $q_c = 0$ reproduces exact analytical $\Delta T_{\max} = \frac{1}{2}Z T_c^2$ to $< 10^{-12}$!

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
ZT_300K,dT_max_fvm_K,dT_max_exact_K,rel_err
0.8535483870967743,73.1848323759915,73.18483237599551,5.475808168963443e-14
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
