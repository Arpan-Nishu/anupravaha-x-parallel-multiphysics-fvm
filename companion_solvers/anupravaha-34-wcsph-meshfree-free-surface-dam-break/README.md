# Meshfree Wendland-C2 Weakly Compressible SPH (WCSPH) Dam-Break Free-Surface Solver (`anupravaha-34-wcsph-meshfree-free-surface-dam-break`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Lagrangian Meshfree Free-Surface Sloshing & Splash Complement to Eulerian CLSVOF
- **Topics:** `smoothed-particle-hydrodynamics,wcsph,free-surface,dam-break,meshfree,cfd`

## Mathematical Formulation & Worked Example
$$p_a = \frac{\rho_0 c_0^2}{\gamma}\!\left[\left(\frac{\rho_a}{\rho_0}\right)^\gamma - 1\right], \qquad \frac{d\mathbf{v}_a}{dt} = -\sum_{b} m_b\!\left(\frac{p_a}{\rho_a^2} + \frac{p_b}{\rho_b^2} + \Pi_{ab}\right)\nabla_a W_{ab} + \mathbf{g}$$
where $W_{ab}$ denotes 2D Wendland $C^2$ quintic kernel ($\frac{7}{4\pi h^2}(1 - \frac{q}{2})^4(2q + 1)$ for $q = r/h \le 2$), $\gamma = 7$ denotes Tait equation-of-state stiffness exponent, and $\Pi_{ab}$ denotes Monaghan artificial viscosity (Monaghan, 1994; Wendland, 1995). Worked example: releasing a $0.4\,\mathrm{m}\times 0.6\,\mathrm{m}$ water column in a rigid basin preserves particle mass exactly (`0.0` drift) while accelerating the dam-break toe surge monotonically across the dry bed.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
n_particles,front_surge_gain_m,cm_y_drop_m,mass_err
70,0.0842484143776216,0.06949582762584725,0.0
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
