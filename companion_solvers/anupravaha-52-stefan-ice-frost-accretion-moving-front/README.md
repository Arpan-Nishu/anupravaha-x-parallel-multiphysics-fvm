# Exact Neumann-Stefan Moving Solidification & Ice-Accretion Front FVM Verification (`anupravaha-52-stefan-ice-frost-accretion-moving-front`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Phase-Change Moving-Boundary Verification Anchor for AnuPravaha Solidification Modules
- **Topics:** `stefan-problem,solidification,phase-change,moving-boundary,enthalpy-method,heat-transfer`

## Mathematical Formulation & Worked Example
$$\lambda\,e^{\lambda^2}\,\mathrm{erf}(\lambda) = \frac{\mathrm{Ste}}{\sqrt{\pi}}, \qquad s_{\mathrm{exact}}(t) = 2\lambda\sqrt{\alpha_s t}, \qquad \mathrm{Ste} = \frac{c_p(T_m - T_w)}{L_f}$$
where $\mathrm{Ste}$ denotes Stefan number, $\lambda$ denotes transcendental similarity root, and $s(t)$ denotes moving solid-liquid interface position (Stefan, 1891; Alexiades & Solomon, 1993). Worked example: at $\mathrm{Ste} = 0.50$, front-immobilized Landau-coordinate FVM matches the exact transcendental Stefan root $\lambda = 0.46479$ and final front thickness within $0.1\%$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
stefan_Ste,lambda_exact,s_fvm,s_exact,front_rel_err
0.5,0.46478592064624435,0.6237979558135366,0.6237143051248455,0.00013411699555993176
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
