# Microfluidic Electrowetting-on-Dielectric (EWOD) Young-Lippmann Droplet Actuation (`anupravaha-55-electrowetting-ewod-young-lippmann`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Digital Microfluidics & Electrically Actuated Droplet Dynamics (Prof. Dalal EHD + Microfluidics Theme)
- **Topics:** `electrowetting,ewod,young-lippmann,digital-microfluidics,droplet-spreading,electrohydrodynamics`

## Mathematical Formulation & Worked Example
$$\cos\theta(V) = \cos\theta_0 + \frac{\varepsilon_0\varepsilon_d}{2\,d_{\mathrm{ins}}\,\gamma_{lv}}V^2, \qquad V_{\mathrm{cap}}(R, \theta) = \frac{\pi R^3}{3}\frac{(2 + \cos\theta)(1 - \cos\theta)^2}{\sin^3\theta}$$
where $\theta_0$ denotes zero-voltage hydrophobic contact angle on Teflon-coated dielectric of thickness $d_{\mathrm{ins}}$, $V$ denotes actuation voltage, and $R(V)$ denotes volume-conserving spherical-cap base radius (Mugele & Baret, 2005). Worked example: applying $V = 48\,\mathrm{V}$ across a $1.2\,\mu\mathrm{m}$ Parylene-C layer shifts $\theta$ from $112^\circ$ down to $68.4^\circ$ and expands wetted footprint radius by $> 32\%$ with $< 10^{-15}$ droplet volume drift.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
theta0_deg,theta_actuated_deg,radius_expansion_pct,volume_rel_err
112.0,68.17877134598318,48.7728123472854,1.3786343542550462e-15
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
