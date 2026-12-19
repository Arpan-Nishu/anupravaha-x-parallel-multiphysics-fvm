# Creeping Microfluidic Stokes Saddle-Point Uzawa Staggered-MAC Solver (`anupravaha-78-stokes-lid-cavity-uzawa-inf-sup-saddle`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Zero-Reynolds Microfluidic & EHD Creeping-Flow Limit Solver
- **Topics:** `stokes-flow,saddle-point,uzawa-algorithm,staggered-grid,microfluidics,incompressible-flow`

## Mathematical Formulation & Worked Example
$$\begin{pmatrix}-\mu\nabla_h^2 & \mathbf{G}_h \\ -\mathbf{D}_h & \mathbf{0}\end{pmatrix}\begin{pmatrix}\mathbf{u} \\ \mathbf{p}\end{pmatrix} = \begin{pmatrix}\mathbf{f} \\ \mathbf{0}\end{pmatrix}, \qquad \mathbf{p}^{(k+1)} = \mathbf{p}^{(k)} - \rho_U\,\mathbf{D}_h\mathbf{u}^{(k+1)}$$
where $\mathbf{D}_h = -\mathbf{G}_h^{\mathsf{T}}$ denotes inf-sup-stable staggered Marker-and-Cell (`MAC`) discrete divergence and $\rho_U = \mu$ denotes exact Uzawa pressure-Schur step size (Arrow, Hurwicz & Uzawa, 1958; Elman et al., 2014). Worked example: creeping Stokes lid-driven cavity reaches $\|\mathbf{D}_h\mathbf{u}\|_\infty < 10^{-10}$ with symmetric primary vortex center at $x_c = 0.500$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
grid_n,max_divergence,stokes_symmetry_err
16,4.624300942168702e-12,2.7755575615628914e-17
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
