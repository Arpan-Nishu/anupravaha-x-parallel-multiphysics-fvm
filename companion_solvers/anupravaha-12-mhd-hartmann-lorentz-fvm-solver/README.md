# Magnetohydrodynamic (MHD) Hartmann Channel & Lorentz-Damped Liquid-Metal FVM Solver (`anupravaha-12-mhd-hartmann-lorentz-fvm-solver`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Prof. Amaresh Dalal's Hybrid Unstructured Magnetohydrodynamic (MHD) Solver Publications
- **Topics:** `magnetohydrodynamics,mhd,hartmann-flow,liquid-metal,lorentz-force,cfd`

## Mathematical Formulation & Worked Example
$$\mu\frac{d^2 u}{dy^2} - \sigma_e B_0^2 u = \frac{dp}{dx}, \qquad \frac{u(y)}{u_{\max}} = \frac{\cosh(\mathrm{Ha}) - \cosh(\mathrm{Ha}\,y/H)}{\cosh(\mathrm{Ha}) - 1}, \qquad \mathrm{Ha} = B_0 H\sqrt{\frac{\sigma_e}{\mu}}$$
where $u(y)$ denotes streamwise velocity across half-height $y \in [-H, H]$ ($\mathrm{m\,s^{-1}}$), $B_0$ denotes transverse magnetic flux density ($\mathrm{T}$), $\sigma_e$ denotes liquid-metal electrical conductivity ($\mathrm{S\,m^{-1}}$), $\mu$ denotes dynamic viscosity ($\mathrm{Pa\,s}$), and $\mathrm{Ha}$ denotes Hartmann number governing magnetic boundary-layer thinning $\delta_{\mathrm{Ha}} \sim H / \mathrm{Ha}$ (Hartmann, 1937; Moreau, 1990; Dalal unstructured MHD series). Worked example: at $\mathrm{Ha} = 10$, Hartmann boundary-layer thickness shrinks to $\delta_{\mathrm{Ha}} = 0.10 H$, flattening the core velocity plug profile.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
Ha,u_center_sim,u_center_exact,rel_l2_err
2.0,0.18354351179104622,0.18354021333378145,8.093170107871757e-05
10.0,0.009999081464197477,0.009999088846808784,0.0006537676970465132
25.0,0.001599999999946929,0.0015999999999545907,0.0024625334180097573
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
