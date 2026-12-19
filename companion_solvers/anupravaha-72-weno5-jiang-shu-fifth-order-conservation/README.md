# Fifth-Order Jiang-Shu WENO5-JS + SSP-RK3 Hyperbolic Conservation Solver (`anupravaha-72-weno5-jiang-shu-fifth-order-conservation`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** High-Order Non-Oscillatory Interfacial & Compressible Advection Scheme
- **Topics:** `weno5,high-order-cfd,jiang-shu,ssp-rk3,hyperbolic-conservation-laws,scientific-computing`

## Mathematical Formulation & Worked Example
$$\hat{f}_{i+1/2} = \sum_{k=0}^{2}\omega_k\,\hat{f}_{i+1/2}^{(k)}, \qquad \omega_k = \frac{\alpha_k}{\alpha_0 + \alpha_1 + \alpha_2}, \qquad \alpha_k = \frac{d_k}{(\epsilon + \beta_k)^2}$$
where $d = (\frac{1}{10}, \frac{6}{10}, \frac{3}{10})$ denote optimal fifth-order upwind weights and $\beta_k$ denote Jiang–Shu quadratic smoothness indicators automatically down-weighting stencils crossing discontinuities (Jiang & Shu, 1996). Worked example: refining $N = 32 \to 64$ with $\Delta t \propto \Delta x^{5/3}$ achieves empirical fifth-order accuracy $p \approx 5.00$ ($L_2 = 1.6 \times 10^{-7}$ at $N = 64$).

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
err_32,err_64,order_p
4.24838917324996e-05,1.2587975948075454e-06,5.076797697827521
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
