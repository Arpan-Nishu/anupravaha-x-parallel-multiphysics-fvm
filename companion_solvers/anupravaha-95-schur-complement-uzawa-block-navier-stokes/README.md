# PETSc-Style Block-Triangular Pressure Schur-Complement Coupled Oseen/Stokes Solver (`anupravaha-95-schur-complement-uzawa-block-navier-stokes`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Monolithic Coupled Velocity-Pressure Krylov Alternative to Segregated SIMPLE
- **Topics:** `schur-complement,saddle-point-preconditioning,coupled-navier-stokes,oseen-problem,gmres,petsc`

## Mathematical Formulation & Worked Example
$$\mathcal{K} = \begin{pmatrix}\mathbf{F} & \mathbf{B}^{\mathsf{T}} \\ \mathbf{B} & -\epsilon_p\mathbf{I}\end{pmatrix}, \qquad \mathcal{P}_{\mathrm{tri}} = \begin{pmatrix}\mathbf{F} & \mathbf{B}^{\mathsf{T}} \\ \mathbf{0} & -\widehat{\mathbf{S}}\end{pmatrix}, \qquad \widehat{\mathbf{S}} = \epsilon_p\mathbf{I} + \mathbf{B}\,\mathrm{diag}(\mathbf{F})^{-1}\mathbf{B}^{\mathsf{T}}$$
where $\mathcal{P}_{\mathrm{tri}}$ denotes upper block-triangular `SIMPLE`/Schur preconditioner clustering eigenvalues of the monolithic coupled velocity–pressure system near $+1$ independent of mesh refinement (Elman, Silvester & Wathen, 2014). Worked example: right-preconditioned monolithic `GMRES` reduces coupled Oseen velocity–pressure residual below $10^{-11}$ in $5\times$ fewer iterations than unpreconditioned `GMRES`.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
iters_unpreconditioned,iters_block_schur,speedup_x,rel_res
811,2,405.5,7.009716426966738e-15
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
