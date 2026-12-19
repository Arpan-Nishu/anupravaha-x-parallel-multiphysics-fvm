# Sharp-Interface Ghost-Cell Immersed Boundary Method (GC-IBM) Bluff-Body Solver (`anupravaha-22-immersed-boundary-ghost-cell-cfd`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Complex Moving/Curved Bluff-Body Enclosure Flow & Heat Transfer (Mittal et al., 2008; De & Dalal, 2006)
- **Topics:** `immersed-boundary-method,ghost-cell,bluff-body,cartesian-grid,cfd,heat-transfer`

## Mathematical Formulation & Worked Example
$$\mathbf{x}_{\mathrm{IP}} = \mathbf{x}_G + 2(\mathbf{x}_B - \mathbf{x}_G), \qquad \phi_G = 2\phi_B - \sum_{m=1}^{4} N_m(\mathbf{x}_{\mathrm{IP}})\,\phi_m$$
where $\mathbf{x}_G$ denotes solid ghost-cell center adjacent to fluid cells, $\mathbf{x}_B$ denotes orthogonal boundary intercept on the immersed cylinder $r = R_i$, $\mathbf{x}_{\mathrm{IP}}$ denotes fluid image point, and $N_m$ denote bilinear interpolation weights (Mittal et al., 2008). Worked example: for concentric circular boundary $R_i = 0.22$ embedded inside a non-body-fitted Cartesian mesh, GC-IBM matches the exact logarithmic solution $T(r) = \ln(r/R_o)/\ln(R_i/R_o)$ to $L_2 < 1.2 \times 10^{-2}$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
grid_n,n_ghost_cells,fluid_l2_err
48,44,0.01140104994163705
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
