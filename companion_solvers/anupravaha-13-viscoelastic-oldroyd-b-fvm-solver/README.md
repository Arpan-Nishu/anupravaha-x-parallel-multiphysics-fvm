# Non-Newtonian Power-Law & Viscoelastic Oldroyd-B Polymer Channel Flow FVM Solver (`anupravaha-13-viscoelastic-oldroyd-b-fvm-solver`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Prof. Amaresh Dalal's Single-Phase and Two-Phase Viscoelastic Unstructured Flow Solver Publications
- **Topics:** `viscoelastic,oldroyd-b,non-newtonian,rheology,finite-volume,cfd`

## Mathematical Formulation & Worked Example
$$\boldsymbol{\tau}_p + \lambda_1 \stackrel{\nabla}{\boldsymbol{\tau}}_p = 2\eta_p \mathbf{D}, \qquad \tau_{xx}(y) = 2\eta_p\lambda_1\left(\frac{du}{dy}\right)^2, \qquad \tau_{xy}(y) = \eta_p\frac{du}{dy}$$
where $\boldsymbol{\tau}_p$ denotes polymeric extra-stress tensor ($\mathrm{Pa}$), $\stackrel{\nabla}{\boldsymbol{\tau}}_p = \frac{D\boldsymbol{\tau}_p}{Dt} - (\nabla\mathbf{u})^{\mathsf{T}}\boldsymbol{\tau}_p - \boldsymbol{\tau}_p(\nabla\mathbf{u})$ denotes Oldroyd's (1950) upper-convected derivative, $\lambda_1$ denotes polymer relaxation time ($\mathrm{s}$), $\eta_p = (1 - \beta)\eta_0$ denotes polymeric viscosity ($\mathrm{Pa\,s}$), and $\mathrm{Wi} = \lambda_1 U / H$ denotes Weissenberg number generating quadratic first normal stress difference $N_1 = \tau_{xx} - \tau_{yy} = 2\eta_p\lambda_1 \dot{\gamma}^2$ (Oldroyd, 1950; Fattal & Kupferman, 2004; Dalal viscoelastic series). Worked example: at wall shear rate $\dot{\gamma}_w = 3.0\,\mathrm{s^{-1}}$, $\eta_p = 0.6\,\mathrm{Pa\,s}$, and $\lambda_1 = 0.8\,\mathrm{s}$, $\tau_{xx,w} = 2(0.6)(0.8)(9.0) = 8.64\,\mathrm{Pa}$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
Wi,beta,u_rel_l2,txx_rel_l2,max_N1_sim
1.2,0.4,5.191763213694257e-07,8.376434647556857e-08,5.616900400865524
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
