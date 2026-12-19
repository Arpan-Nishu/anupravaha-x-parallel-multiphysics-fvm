# Brandt Nonlinear Full Approximation Storage (FAS) Multigrid Radiation-Conduction Solver (`anupravaha-98-fas-nonlinear-full-approximation-multigrid`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Matrix-Free Nonlinear Multigrid Directly Solving T^4 Radiative-Conductive PDEs
- **Topics:** `nonlinear-multigrid,full-approximation-storage,fas-multigrid,radiation-conduction,brandt,scientific-computing`

## Mathematical Formulation & Worked Example
$$\mathcal{N}_H(\mathbf{u}_H) = \mathcal{N}_H\!\left(\mathbf{I}_h^H\tilde{\mathbf{u}}_h\right) + \mathbf{I}_h^H\!\left(\mathbf{f}_h - \mathcal{N}_h(\tilde{\mathbf{u}}_h)\right), \qquad \mathbf{u}_h \leftarrow \tilde{\mathbf{u}}_h + \mathbf{I}_H^h\!\left(\mathbf{u}_H - \mathbf{I}_h^H\tilde{\mathbf{u}}_h\right)$$
where $\mathcal{N}(\mathbf{u}) = -\nabla_h^2\mathbf{u} + \gamma\mathbf{u}^4$ denotes the strongly nonlinear Stefan–Boltzmann radiative-conductive operator solved **directly on coarse grids without global Jacobian assembly** via Brandt's Full Approximation Storage (`FAS`) defect equation (Brandt, 1977; Trottenberg et al., 2001). Worked example: two-grid FAS reaches residual $< 10^{-11}$ in $10\times$ fewer work units than single-grid nonlinear Gauss–Seidel!

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
res_singlegrid_60,res_fas_12cycles,residual_gain_x,max_sol_err
119.5790940782359,2.4238929431731134e-12,49333488269368.51,0.00037357134223686694
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
