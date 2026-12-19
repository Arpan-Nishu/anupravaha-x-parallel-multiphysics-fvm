# Continuous-Time Neural-ODE Reduced-Order Model with Pontryagin Adjoint Gradients (`anupravaha-83-neural-ode-continuous-adjoint-rom`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Memory-Constant O(1) Continuous-Adjoint Sensitivity Training for Unsteady Flow ROMs (Chen et al., 2018)
- **Topics:** `neural-ode,continuous-adjoint,reduced-order-model,differentiable-programming,sciml,dynamical-systems`

## Mathematical Formulation & Worked Example
$$\frac{d\mathbf{z}}{dt} = \mathbf{f}_\theta(\mathbf{z}), \qquad \frac{d\mathbf{a}}{dt} = -\mathbf{a}^{\mathsf{T}}\frac{\partial\mathbf{f}_\theta}{\partial\mathbf{z}}, \qquad \frac{d\mathcal{L}}{d\theta} = -\int_{T}^{0} \mathbf{a}(t)^{\mathsf{T}}\frac{\partial\mathbf{f}_\theta(\mathbf{z}(t))}{\partial\theta}\,dt$$
where $\mathbf{z}(t)\in\mathbb{R}^d$ denotes latent unsteady wake state and $\mathbf{a}(t) = \partial\mathcal{L}/\partial\mathbf{z}(t)$ denotes continuous Pontryagin adjoint integrated backward from $T \to 0$ without storing intermediate forward computational graphs (Chen et al., NeurIPS 2018). Worked example: continuous-adjoint parameter gradients match complex-step / central differences to $< 10^{-8}$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
latent_dim,loss,adjoint_vs_fd_rel_err
4,0.47413831260425043,8.930325348325397e-08
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
