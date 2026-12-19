# Preconditioned Krylov (PCG, BiCGSTAB, GMRES) & Two-Level Aggregation AMG Solver (`anupravaha-02-parallel-krylov-amg-cfd-solvers`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Sutradhar (2022) & Sahu (2021) M.Tech. Theses on Parallel Unstructured Navier-Stokes Solvers under Prof. Amaresh Dalal
- **Topics:** `krylov,bicgstab,amg,multigrid,linear-algebra,cfd,scientific-computing`

## Mathematical Formulation & Worked Example
$$\mathbf{M}_{\mathrm{2AMG}}^{-1}\mathbf{r} = \mathbf{S}_{\nu_2}\!\left(\mathbf{P}\,\mathbf{A}_c^{-1}\mathbf{R}\,\mathbf{r}\right), \qquad \mathbf{A}_c = \mathbf{R}\,\mathbf{A}\,\mathbf{P}, \qquad \mathbf{R} = \mathbf{P}^{\mathsf{T}}$$
where $\mathbf{A} \in \mathbb{R}^{n \times n}$ denotes sparse Finite Volume pressure-Poisson operator, $\mathbf{P}$ denotes piecewise-constant cell-aggregation prolongation matrix, $\mathbf{R} = \mathbf{P}^{\mathsf{T}}$ denotes Galerkin restriction operator, $\mathbf{A}_c$ denotes coarse-level operator, and $\mathbf{S}_{\nu_2}$ denotes damped Jacobi post-smoother (Van der Vorst, 1992; Saad, 2003). Worked example: on a $40 \times 40$ Poisson grid ($n = 1600$), two-level Algebraic Multigrid (AMG) preconditioning reduces Conjugate Gradient iterations from $118$ (unpreconditioned) to $29$ ($4.07\times$ iteration reduction).

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
dof,jacobi_pcg_iters,amg_pcg_iters,iter_speedup,amg_rel_err
1296,121,18,6.722222222222222,9.262218479525309e-12
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
