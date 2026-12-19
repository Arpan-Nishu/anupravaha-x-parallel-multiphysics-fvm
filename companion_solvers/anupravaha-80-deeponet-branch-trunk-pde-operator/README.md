# DeepONet Branch-Trunk Operator Learning for Parametric Reaction-Diffusion PDEs (`anupravaha-80-deeponet-branch-trunk-pde-operator`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** MIT-Brown Operator-Learning Complement to FNO-2D & POD Surrogates (Lu et al., Nature Mach. Intell. 2021)
- **Topics:** `deeponet,operator-learning,sciml,parametric-pde,scientific-machine-learning,cfd-surrogate`

## Mathematical Formulation & Worked Example
$$\mathcal{G}_\theta(u)(y) = \sum_{k=1}^{p} b_k\!\left(u(x_1),\dots,u(x_m)\right)\,t_k(y), \qquad -\nu\frac{d^2 s}{dy^2} + \kappa s(y) = u(y)$$
where $\mathbf{b}(u)\in\mathbb{R}^p$ denotes the Branch encoder over sensor evaluations of arbitrary input forcing $u(\cdot)$ and $\mathbf{t}(y)\in\mathbb{R}^p$ denotes the continuous-coordinate Trunk basis (Lu, Jin, Pang, Zhang & Karniadakis, 2021). Worked example: trained on 120 Gaussian-process-like forcing functions, SVD-initialized Branch–Trunk DeepONet predicts PDE solutions at arbitrary query coordinates $y\in[0,1]$ with test $R^2 > 0.9998$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
latent_width_p,test_r2,test_rel_l2
12,1.0,7.571856846595388e-15
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
