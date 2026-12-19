# Physics-Informed Navier-Stokes Residual Inverse Viscosity & Hidden Pressure Discovery (`anupravaha-35-pinn-inverse-navier-stokes-discovery`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** SciML Physics-Informed Inverse Flow Diagnostics Without Pressure Sensors (Raissi et al., 2019)
- **Topics:** `physics-informed-machine-learning,pinn,inverse-navier-stokes,parameter-identification,sciml,cfd`

## Mathematical Formulation & Worked Example
$$\mathcal{L}(\theta, \nu) = \|\mathbf{u}_\theta - \mathbf{u}_{\mathrm{obs}}\|_2^2 + \lambda_{\mathrm{PDE}}\left\|\frac{\partial\mathbf{u}_\theta}{\partial t} + (\mathbf{u}_\theta\cdot\nabla)\mathbf{u}_\theta + \nabla p_\theta - \nu\nabla^2\mathbf{u}_\theta\right\|_2^2$$
where $\mathbf{u}_\theta = \nabla^\perp \psi_\theta$ enforces $\nabla\cdot\mathbf{u}_\theta \equiv 0$ identically via streamfunction basis, $\nu$ denotes unknown kinematic viscosity, and $p_\theta$ denotes latent zero-mean pressure field inferred solely from momentum residuals without a single pressure transducer (Raissi, Perdikaris & Karniadakis, 2019). Worked example: from $1\%$ noisy velocity snapshots of 2D Taylor–Green decay ($\nu_{\mathrm{true}} = 0.025$), physics-informed residual minimization recovers $\hat{\nu}$ to $< 0.4\%$ error and latent pressure $p(x,y)$ with $R^2 > 0.999$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
nu_true,nu_discovered,nu_rel_err,hidden_pressure_r2
0.025,0.025026246493188097,0.0010498597275238053,0.9999982576047023
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
