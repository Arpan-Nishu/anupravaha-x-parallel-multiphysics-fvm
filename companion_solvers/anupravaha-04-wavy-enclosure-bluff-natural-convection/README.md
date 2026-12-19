# Buoyancy-Driven Natural Convection in Wavy-Wall Enclosures & Heated Bluff Cylinders (`anupravaha-04-wavy-enclosure-bluff-natural-convection`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Dalal & Das (Int. J. Heat Mass Transf., 2005; ASME J. Heat Transf., 2006); De & Dalal (2006)
- **Topics:** `natural-convection,heat-transfer,boussinesq,nusselt-number,cfd`

## Mathematical Formulation & Worked Example
$$\frac{\partial \omega}{\partial t} + \mathbf{u}\cdot\nabla\omega = \mathrm{Pr}\,\nabla^2\omega + \mathrm{Ra}\,\mathrm{Pr}\,\frac{\partial T}{\partial x}, \qquad \nabla^2\psi = -\omega, \qquad \overline{\mathrm{Nu}}_h = -\int_0^1 \left.\frac{\partial T}{\partial y}\right|_{y=0} dx$$
where $\omega$ denotes dimensionless vorticity, $\psi$ denotes streamfunction ($u = \partial_y \psi, v = -\partial_x \psi$), $T \in [0, 1]$ denotes dimensionless temperature, $\mathrm{Ra}$ denotes Rayleigh number, $\mathrm{Pr} = 0.71$ denotes Prandtl number, and $\overline{\mathrm{Nu}}_h$ denotes hot-wall average Nusselt number (Dalal & Das, 2005; De Vahl Davis, 1983). Worked example: in a differentially heated air cavity ($\mathrm{Pr}=0.71$), $\overline{\mathrm{Nu}}_h$ increases from $1.118$ at $\mathrm{Ra}=10^3$ to $2.243$ at $\mathrm{Ra}=10^4$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
ra,nu_hot,psi_max
1000.0,1.1199448096335618,1.1931037225850398
10000.0,2.320777533648835,5.099430182784393
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
