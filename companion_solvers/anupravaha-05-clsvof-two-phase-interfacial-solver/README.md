# Coupled Level-Set and Volume-of-Fluid (CLSVOF) Interfacial Curvature & Advection Solver (`anupravaha-05-clsvof-two-phase-interfacial-solver`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Jai Manik (2017) PhD Thesis under Prof. Amaresh Dalal: Well-Balanced Algorithms for 3D Binary Immiscible Flows
- **Topics:** `multiphase-flow,vof,level-set,clsvof,surface-tension,interfacial-flows`

## Mathematical Formulation & Worked Example
$$\frac{\partial \alpha}{\partial t} + \nabla\cdot(\mathbf{u}\alpha) = 0, \qquad \kappa = -\nabla\cdot\!\left(\frac{\nabla\psi}{\|\nabla\psi\|_2}\right), \qquad \mathbf{f}_{\sigma} = \sigma\,\kappa\,\nabla\alpha$$
where $\alpha \in [0, 1]$ denotes liquid Volume-of-Fluid (VOF) fraction conserving mass, $\psi$ denotes signed-distance Level-Set function ($\|\nabla\psi\|_2 = 1$), $\kappa$ denotes interfacial mean curvature ($\mathrm{m^{-1}}$, exact $\kappa = 1/R$ for circle of radius $R$), $\sigma$ denotes surface tension ($\mathrm{N\,m^{-1}}$), and $\mathbf{f}_{\sigma}$ denotes Brackbill's (1992) Continuum Surface Force (Sussman & Puckett, 2000; Manik & Dalal, 2017). Worked example: for a droplet of radius $R = 0.20\,\mathrm{m}$ and $\sigma = 0.072\,\mathrm{N\,m^{-1}}$, $\kappa = 5.00\,\mathrm{m^{-1}}$ and Laplace pressure jump $\Delta p = \sigma\kappa = 0.360\,\mathrm{Pa}$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
grid_n,kappa_sim,kappa_exact,curvature_rel_err,mass_conservation_err,shape_l1_err
64,4.979719460633497,5.0,0.004056107873300618,2.1840497809042331e-16,0.022617613682862497
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
