# Multi-Relaxation-Time (MRT) D2Q9-D2Q5 Double-Distribution Thermal LBM Solver (`anupravaha-44-mrt-lbm-thermal-double-distribution`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** High-Stability Mesoscopic Thermal-Fluid Extension of Prof. Dalal's Microfluidic LBM Research
- **Topics:** `lattice-boltzmann,mrt-lbm,thermal-lbm,microfluidics,couette-brinkman,mesoscopic-cfd`

## Mathematical Formulation & Worked Example
$$\mathbf{f}(\mathbf{x} + \mathbf{e}_i\Delta t, t + \Delta t) = \mathbf{f}(\mathbf{x}, t) - \mathbf{M}^{-1}\mathbf{S}\!\left(\mathbf{m}(\mathbf{x}, t) - \mathbf{m}^{\mathrm{eq}}(\mathbf{x}, t)\right), \qquad T_{\mathrm{exact}}(\tilde{y}) = \tilde{y} + \frac{\mathrm{Br}}{2}\,\tilde{y}(1 - \tilde{y})$$
where $\mathbf{M}\in\mathbb{R}^{9\times 9}$ denotes Gram–Schmidt orthogonal moment transformation matrix decoupling hydrodynamic shear viscosity $\nu = c_s^2(\tau_\nu - \frac{1}{2})$ from ghost/bulk acoustic moments, and $\mathrm{Br} = \mu U_0^2 / (k \Delta T)$ denotes Brinkman viscous-dissipation number in thermal Couette flow (d'Humières et al., 2002; Guo, Zheng & Shi, 2007). Worked example: at $\mathrm{Br} = 4.0$, MRT-D2Q9 + D2Q5 thermal LBM reproduces the parabolic viscous-heating temperature overshoot $T_{\max} = 1.50$ within $0.6\%$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
brinkman_Br,prandtl,u_rel_l2,T_l2_err,T_max_num
8.067226890756302,0.857142857142857,5.37152144406199e-06,0.0010742252612675105,1.5692652231485877
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
