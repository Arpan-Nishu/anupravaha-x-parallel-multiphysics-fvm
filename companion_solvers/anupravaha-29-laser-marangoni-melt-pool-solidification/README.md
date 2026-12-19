# Concentrated-Energy-Beam Thermocapillary Marangoni Melt-Pool & Solidification FVM (`anupravaha-29-laser-marangoni-melt-pool-solidification`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Prof. Amaresh Dalal Research Theme: Phase Change & Melt-Pool Transport Under Concentrated Energy Beams
- **Topics:** `marangoni-convection,melt-pool,laser-welding,solidification,additive-manufacturing,cfd`

## Mathematical Formulation & Worked Example
$$\mu\left.\frac{\partial u}{\partial y}\right|_{y=H} = \gamma_T\,\frac{\partial T}{\partial x}, \qquad \mathrm{Ma} = \frac{|\gamma_T|\,\Delta T\,L}{\mu\,\alpha}, \qquad f_l(T) = \mathrm{clip}\!\left(\frac{T - T_s}{T_l - T_s},\,0,\,1\right)$$
where $\gamma_T = \partial\sigma/\partial T$ denotes temperature coefficient of surface tension, $\mathrm{Ma}$ denotes Marangoni number, and $f_l(T)$ denotes liquidus fraction damping solid-region velocity via Carman–Kozeny sink ( Kou, 2003; Brent et al., 1988). Worked example: under a Gaussian laser heat flux on top surface $y = H$, pure alloy $\gamma_T < 0$ drives outward surface shear widening the melt pool, whereas active-sulfur reversal $\gamma_T > 0$ drives inward radial convergence deepening melt penetration.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
width_gamma_neg,depth_gamma_neg,width_gamma_pos,depth_gamma_pos,u_surf_right_neg,u_surf_right_pos
0.42857142857142855,0.125,0.3571428571428571,0.1607142857142858,2.151131333118799,-2.3448624294648575
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
