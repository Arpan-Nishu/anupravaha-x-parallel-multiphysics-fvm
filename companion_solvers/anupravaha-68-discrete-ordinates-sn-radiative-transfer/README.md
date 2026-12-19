# S_N Gauss-Legendre Discrete Ordinates Method (DOM) Radiative Transfer Solver (`anupravaha-68-discrete-ordinates-sn-radiative-transfer`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Higher-Order Angular Radiation Transport Upgrade Beyond P1 Spherical Harmonics
- **Topics:** `radiative-heat-transfer,discrete-ordinates,sn-method,participating-media,boiler-radiation,cfd`

## Mathematical Formulation & Worked Example
$$\mu_m\frac{dI_m}{dx} + \beta I_m = \beta(1 - \omega_0)I_b(x) + \frac{\beta\omega_0}{2}\sum_{m'=1}^{M} w_{m'} I_{m'}(x), \qquad q_r(x) = \sum_{m=1}^{M} w_m \mu_m I_m(x)$$
where $\{\mu_m, w_m\}_{m=1}^M$ denote $S_8$ Gauss–Legendre angular ordinates on $[-1, 1]$, $\beta = \kappa + \sigma_s$ denotes extinction coefficient, and $\omega_0 = \sigma_s / \beta$ denotes single-scattering albedo (Modest, 2013; Chandrasekhar, 1960). Worked example: in radiative equilibrium ($\omega_0 = 1$), $S_8$ diamond-difference sweeping preserves spatially uniform net radiative heat flux $dq_r/dx = 0$ across optical thickness $\tau_L = 2.0$ to $< 10^{-13}$!

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
optical_thickness,dimensionless_heat_flux_psi,flux_divergence_rel_err
2.0,0.3908727566729332,5.2546834244453935e-15
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
