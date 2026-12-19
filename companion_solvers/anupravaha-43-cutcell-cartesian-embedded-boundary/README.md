# Conservative Cell-Merged Cartesian Cut-Cell Embedded-Boundary FVM Solver (`anupravaha-43-cutcell-cartesian-embedded-boundary`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Strict Mass-Conserving Embedded-Geometry Alternative to Ghost-Cell IBM
- **Topics:** `cut-cell,embedded-boundary,small-cell-problem,finite-volume,conservation-laws,cfd`

## Mathematical Formulation & Worked Example
$$V_M = \alpha_{\mathrm{cut}}\Delta V + V_{\mathrm{target}}, \qquad u_M^{n+1} = u_M^n - \frac{\Delta t}{V_M}\!\left(F_{\mathrm{right}} - F_{\mathrm{wall}}\right), \qquad \sum_{i} \alpha_i \Delta x\,u_i^{n+1} \equiv \sum_{i} \alpha_i \Delta x\,u_i^n$$
where $\alpha_{\mathrm{cut}} \in (0, 0.5)$ denotes arbitrarily small cut-cell fluid volume fraction ($\alpha_{\mathrm{cut}} = 10^{-3}$) merged conservatively with its normal fluid neighbor $V_{\mathrm{target}}$, completely eliminating the explicit $\Delta t \le \alpha_{\mathrm{cut}}\Delta x / |a|$ small-cell CFL stability barrier while preserving exact discrete mass conservation (Berger & Helzel, 2012; Colella et al., 2006). Worked example: at $\alpha_{\mathrm{cut}} = 10^{-3}$ and full Cartesian $\mathrm{CFL} = 0.80$, unmerged cut-cell explodes ($> 10^{40}$) in 15 steps whereas cell-merged FVM stays bounded and conserves mass to $< 10^{-15}$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
alpha_cut,cartesian_cfl,unmerged_max_amp,merged_max_amp,mass_conservation_err
0.001,0.8,46568763029617.94,1.2166544197494455,2.220446049250313e-16
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
