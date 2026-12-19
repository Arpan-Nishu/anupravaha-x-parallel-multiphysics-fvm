# Ostwald-de Waele Power-Law Non-Newtonian Shear-Thinning Channel FVM Solver (`anupravaha-66-powerlaw-ostwald-non-newtonian-duct-fvm`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Generalized Non-Newtonian Rheology Extension Along Prof. Dalal's Viscoelastic CFD Track
- **Topics:** `non-newtonian-fluid,power-law-fluid,shear-thinning,rheology,finite-volume-method,cfd`

## Mathematical Formulation & Worked Example
$$\frac{d}{dy}\!\left(K\left|\frac{du}{dy}\right|^{n-1}\frac{du}{dy}\right) = -G, \qquad u_{\mathrm{exact}}(y) = \frac{n}{n + 1}\!\left(\frac{G}{K}\right)^{1/n}\!\left(H^{(n+1)/n} - |y|^{(n+1)/n}\right)$$
where $n < 1$ denotes shear-thinning power-law index, $K$ denotes consistency coefficient, and $G = -dp/dx$ denotes pressure gradient (Bird, Armstrong & Hassager, 1987). Worked example: for strongly shear-thinning polymer/blood analog $n = 0.50$, regularized Picard-FVM matches the cubic blunted velocity profile $u(y)/u_{\max} = 1 - |y/H|^3$ to $L_2 < 4 \times 10^{-4}$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
powerlaw_n,u_max_fvm,u_max_exact,rel_l2_err
0.5,1.3333796296300322,1.333333236882716,4.369115489425096e-05
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
