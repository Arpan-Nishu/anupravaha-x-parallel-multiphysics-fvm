# Concentric Rotating-Cylinder Taylor-Couette Annular Swirl FVM Solver (`anupravaha-76-taylor-couette-annular-centrifugal-flow`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Cylindrical Rotating Annulus Viscous Swirl & Torque Verification
- **Topics:** `taylor-couette,rotating-flow,cylindrical-coordinates,finite-volume-method,swirl-flow,cfd`

## Mathematical Formulation & Worked Example
$$\frac{1}{r}\frac{d}{dr}\!\left(r\frac{du_\theta}{dr}\right) - \frac{u_\theta}{r^2} = 0 \implies u_{\theta,\mathrm{exact}}(r) = A r + \frac{B}{r}, \qquad A = -\frac{\Omega_1 R_1^2}{R_2^2 - R_1^2}, \quad B = \frac{\Omega_1 R_1^2 R_2^2}{R_2^2 - R_1^2}$$
where $R_1, R_2$ denote inner rotating ($\Omega_1$) and outer stationary ($\Omega_2 = 0$) cylinder radii (Taylor, 1923). Worked example: cylindrical radial FVM matches $u_{\theta,\mathrm{exact}}(r)$ and inner/outer torque balance $2\pi R_1^2 \tau_{r\theta}(R_1) = 2\pi R_2^2 \tau_{r\theta}(R_2)$ to $< 10^{-4}$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
nr,u_in,rel_l2_err
120,2.0,1.1427725302196238e-05
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
