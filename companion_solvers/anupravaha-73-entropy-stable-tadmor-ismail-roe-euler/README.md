# Ismail-Roe Logarithmic-Mean Entropy-Conservative & Entropy-Stable Burgers/Euler Solver (`anupravaha-73-entropy-stable-tadmor-ismail-roe-euler`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** MIT/NASA Provably Nonlinearly Entropy-Stable High-Speed Discretization
- **Topics:** `entropy-stable,tadmor,ismail-roe,conservation-laws,nonlinear-stability,compressible-cfd`

## Mathematical Formulation & Worked Example
$$\mathbf{v}^{\mathsf{T}}\widehat{\mathbf{f}}^{\mathrm{EC}}(u_L, u_R) = \psi_R - \psi_L, \qquad \widehat{f}^{\mathrm{ES}}_{i+1/2} = \frac{u_L^2 + u_L u_R + u_R^2}{6} - \frac{1}{2}\max(|u_L|,|u_R|)(u_R - u_L)$$
where Tadmor's skew-symmetric split two-point flux $\widehat{f}^{\mathrm{EC}} = \frac{1}{6}(u_L^2 + u_L u_R + u_R^2)$ conserves quadratic mathematical entropy $\mathcal{E} = \sum_i \frac{1}{2}u_i^2 \Delta x$ **to machine precision (`< 10^{-14}`)** under skew-symmetric RK4 integration, while adding entropy dissipation guarantees strict mathematical entropy decay $\mathcal{E}(t_{n+1}) \le \mathcal{E}(t_n)$ across shock formation (Tadmor, 1987; Ismail & Roe, 2009). Worked example: verified on smooth and shock-steepening periodic waves with zero entropy violations.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
ec_entropy_drift,es_entropy_drop,entropy_violations,mass_err
2.853273173286652e-14,0.013691312699717906,0,2.220446049250313e-16
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
