# Deep-Sea Micro-AUV Myring Hull Hydrodynamic Drag & Propulsion Power Optimizer (`anupravaha-23-micro-auv-myring-hull-drag-adjoint-opt`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Prof. Amaresh Dalal Ongoing Sponsored Grant: TIH IIT Guwahati (2025-2027) Micro Autonomous Underwater Vehicle
- **Topics:** `autonomous-underwater-vehicle,auv,hydrodynamics,myring-hull,shape-optimization,cfd`

## Mathematical Formulation & Worked Example
$$C_{D,V}(\lambda, n) = C_f(\mathrm{Re}_L)\,\left[1 + 1.5\,\lambda^{-3/2} + 7\,\lambda^{-3}\right]\frac{S_{\mathrm{wet}}(\lambda, n)}{V_{\mathrm{hull}}^{2/3}}, \qquad C_f = \frac{0.075}{(\log_{10}\mathrm{Re}_L - 2)^2}$$
where $\lambda = L/D$ denotes hull slenderness ratio, $n$ denotes Myring nose contour exponent, $V_{\mathrm{hull}}$ denotes fixed payload displacement volume, $S_{\mathrm{wet}}$ denotes exact axisymmetric surface integral of Myring nose/midbody/tail profile, and $C_f$ denotes ITTC-1957 turbulent skin-friction coefficient (Myring, 1976; Hoerner, 1965). Worked example: for a $V_{\mathrm{hull}} = 4.5\,\mathrm{L}$ Micro-AUV cruising at $U = 1.5\,\mathrm{m\,s^{-1}}$, optimizing $(\lambda, n)$ from stubby baseline $\lambda = 2.6$ to $\lambda^{\star} \approx 6.1$ cuts hydrodynamic propulsion power by $> 26\%$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
power_baseline_W,power_opt_W,cd_vol_opt,opt_L_over_D,opt_nose_n,power_reduction_pct
2.4145793580502737,1.7225316385392744,0.03653629889391349,6.800000000000001,1.6,28.661212446950366
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
