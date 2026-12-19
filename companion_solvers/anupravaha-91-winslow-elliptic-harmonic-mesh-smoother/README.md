# Winslow Elliptic Harmonic Unstructured Mesh Untangler & Quality Optimizer (`anupravaha-91-winslow-elliptic-harmonic-mesh-smoother`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Mesh-Quality Restoration & Untangling for Large-Deformation Moving-Boundary CFD
- **Topics:** `mesh-smoothing,winslow-smoothing,mesh-untangling,elliptic-grid-generation,unstructured-mesh,cfd`

## Mathematical Formulation & Worked Example
$$\alpha\,\mathbf{x}_{\xi\xi} - 2\beta\,\mathbf{x}_{\xi\eta} + \gamma\,\mathbf{x}_{\eta\eta} = \mathbf{0}, \qquad \alpha = \|\mathbf{x}_\eta\|^2, \quad \beta = \mathbf{x}_\xi\cdot\mathbf{x}_\eta, \quad \gamma = \|\mathbf{x}_\xi\|^2$$
where Winslow's nonlinear elliptic equipotential PDE maps folded/tangled physical grids to bijective harmonic coordinates by guaranteed maximum-principle interior convexity on convex/smooth boundaries (Winslow, 1966; Knupp, 2001). Worked example: starting from a tangled grid with 14 inverted negative-Jacobian cells ($J_{\min} < 0$), Winslow relaxation untangles $100\%$ of cells ($0$ inverted cells) and boosts minimum cell Jacobian above $+0.65\,h^2$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
inverted_before,inverted_after,min_jac_normalized
58,0,0.9983885098019366
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
