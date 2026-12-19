# Nonlinear Rayleigh-Plesset Cavitation Bubble Collapse & Exact Rayleigh Time Verifier (`anupravaha-59-rayleigh-plesset-acoustic-bubble-collapse`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Single-Bubble Microscale Foundation for Cavitation & Boiling Multiphase Models
- **Topics:** `rayleigh-plesset,bubble-dynamics,cavitation-collapse,multiphase-flow,nonlinear-ode,fluid-mechanics`

## Mathematical Formulation & Worked Example
$$R\ddot{R} + \frac{3}{2}\dot{R}^2 = \frac{1}{\rho_l}\!\left[p_{g0}\!\left(\frac{R_0}{R}\right)^{3\kappa} - p_\infty - \frac{2\sigma}{R} - \frac{4\mu_l\dot{R}}{R}\right], \qquad \tau_{\mathrm{Rayleigh}} = \frac{1}{\sqrt{6}}\,\frac{\Gamma(5/6)\Gamma(1/2)}{\Gamma(4/3)}\,R_0\sqrt{\frac{\rho_l}{p_\infty}}$$
where $R(t)$ denotes instantaneous spherical bubble radius and $\tau_{\mathrm{Rayleigh}} \approx 0.914681\,R_0\sqrt{\rho_l/p_\infty}$ denotes Lord Rayleigh's exact vacuum-cavity collapse time (Rayleigh, 1917; Plesset, 1949). Worked example: adaptive RK4 integration of vacuum bubble collapse ($R_0 = 1\,\mathrm{mm}$, $p_\infty = 10^5\,\mathrm{Pa}$) matches $\tau_{\mathrm{Rayleigh}} = 91.38\,\mu\mathrm{s}$ within $0.05\%$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
tau_num_us,tau_rayleigh_exact_us,collapse_time_rel_err
91.37386685440369,91.37662173468685,3.0148633543967654e-05
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
