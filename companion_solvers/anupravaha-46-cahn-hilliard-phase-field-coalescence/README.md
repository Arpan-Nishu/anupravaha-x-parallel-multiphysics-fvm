# Semi-Implicit Convex-Splitting Cahn-Hilliard Phase-Field Droplet Coalescence Solver (`anupravaha-46-cahn-hilliard-phase-field-coalescence`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Thermodynamically Consistent Diffuse-Interface Coalescence Complement to Sharp CLSVOF
- **Topics:** `cahn-hilliard,phase-field,droplet-coalescence,diffuse-interface,multiphase-flow,thermodynamics`

## Mathematical Formulation & Worked Example
$$\frac{\phi^{n+1} - \phi^n}{\Delta t} = M\nabla^2\!\left(2\phi^{n+1} - \epsilon^2\nabla^2\phi^{n+1} + (\phi^n)^3 - 3\phi^n\right), \qquad \mathcal{F}[\phi] = \int_\Omega\!\left[\frac{1}{4}(\phi^2 - 1)^2 + \frac{\epsilon^2}{2}|\nabla\phi|^2\right]d\Omega$$
where $\phi\in[-1, 1]$ denotes conserved phase-field order parameter, $\epsilon$ denotes diffuse-interface thickness, and Eyre's convex-concave splitting guarantees unconditional Ginzburg–Landau free-energy dissipation $\mathcal{F}[\phi^{n+1}] \le \mathcal{F}[\phi^n]$ (Cahn & Hilliard, 1958; Eyre, 1998). Worked example: two kissing circular droplets coalesce smoothly into a single minimum-perimeter equilibrium drop with strictly decreasing $\mathcal{F}(t)$ at every step and $< 10^{-14}$ mass drift.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
energy_initial,energy_final,monotone_violations,bridge_center_phi,mass_conservation_err
0.04764322120082809,0.03803057174193192,0,1.0257939316419629,5.773159728050814e-15
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
