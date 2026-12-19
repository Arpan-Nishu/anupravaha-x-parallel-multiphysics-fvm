# 2nd-Order MUSCL + Venkatakrishnan Differentiable Limiter + HLLC Contact-Resolving Euler Solver (`anupravaha-18-muscl-venkatakrishnan-hllc-euler-fvm`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Prof. Amaresh Dalal's Unstructured Compressible Euler & Shock-Capturing Finite Volume Research
- **Topics:** `compressible-flow,euler-equations,hllc,muscl,venkatakrishnan-limiter,shock-capturing`

## Mathematical Formulation & Worked Example
$$\Phi_V(\Delta_+, \Delta_-) = \frac{\Delta_+^2 + \varepsilon^2 + 2\Delta_-\Delta_+}{\Delta_+^2 + 2\Delta_-^2 + \Delta_-\Delta_+ + \varepsilon^2}, \qquad S_* = \frac{p_R - p_L + \rho_L u_L(S_L - u_L) - \rho_R u_R(S_R - u_R)}{\rho_L(S_L - u_L) - \rho_R(S_R - u_R)}$$
where $\Phi_V \in [0, 2)$ denotes Venkatakrishnan's (1995) smooth $C^\infty$ slope limiter ($\varepsilon^2 = (K\Delta x)^3$) preventing spurious shock oscillations without stalling Newton/adjoint convergence, and $S_*$ denotes Toro's (1994) Harten-Lax-van Leer-Contact (HLLC) middle contact-discontinuity wave speed. Worked example: on Sod's (1978) shock tube ($\rho_L=1, p_L=1$ vs. $\rho_R=0.125, p_R=0.1$), HLLC + Venkatakrishnan MUSCL achieves $L_1$ density error $< 0.016$ at $N = 240$ cells.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
cells,rho_l1_err,rho_min,rho_max
240,0.002632331070830708,0.12499676729339669,1.000093416175804
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
