# Liou AUSM+-up All-Speed Low-Mach-to-Supersonic Pressure-Velocity Flux Solver (`anupravaha-71-ausm-plus-up-all-speed-mach-flux`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Unified All-Speed Incompressible-to-Supersonic Solver Bridge for AnuPravaha
- **Topics:** `ausm-plus-up,all-speed-cfd,low-mach,supersonic-flow,flux-splitting,compressible-cfd`

## Mathematical Formulation & Worked Example
$$M_{1/2} = \mathcal{M}_{(4)}^+(M_L) + \mathcal{M}_{(4)}^-(M_R) - \frac{K_p}{f_a}\max(1 - \sigma\bar{M}^2, 0)\frac{p_R - p_L}{\rho_{1/2} a_{1/2}^2}$$
where $\mathcal{M}_{(4)}^\pm$ and $\mathcal{P}_{(5)}^\pm$ denote Liou's fourth- and fifth-degree Mach splitting polynomials and $f_a(M_0) = M_0(2 - M_0)$ scales pressure-velocity diffusion smoothly down to $M \to 10^{-4}$ without losing supersonic shock-capturing crispness (Liou, 2006). Worked example: `AUSM+-up` preserves nonzero acoustic pressure coupling at $M = 10^{-3}$ while resolving a Mach $2.2$ supersonic step shock cleanly.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
low_mach_mdot_response,supersonic_upstream_leakage
3.637347537418976,0.0
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
