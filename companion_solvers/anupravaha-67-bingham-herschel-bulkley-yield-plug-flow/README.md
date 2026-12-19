# Bingham Viscoplastic Papanastasiou Yield-Stress Unyielded Plug-Core FVM Solver (`anupravaha-67-bingham-herschel-bulkley-yield-plug-flow`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Cement Slurry & Yield-Stress Slurry Transport (Ambuja Cement & Industrial Rheology Alignment)
- **Topics:** `bingham-plastic,viscoplastic,yield-stress,papanastasiou,plug-flow,non-newtonian-cfd`

## Mathematical Formulation & Worked Example
$$\mu_{\mathrm{eff}}(\dot{\gamma}) = \mu_p + \frac{\tau_y\!\left(1 - e^{-m|\dot{\gamma}|}\right)}{|\dot{\gamma}|}, \qquad u_{\mathrm{exact}}(y) = \begin{cases}\dfrac{G}{2\mu_p}(H - y_0)^2, & |y| \le y_0 = \tau_y/G \\ \dfrac{G}{2\mu_p}\!\left[(H - y_0)^2 - (|y| - y_0)^2\right], & y_0 < |y| \le H\end{cases}$$
where $\tau_y$ denotes Bingham yield stress, $y_0 = \tau_y / G$ denotes exact rigid unyielded plug half-width, and $m = 800$ denotes Papanastasiou exponential regularization parameter (Papanastasiou, 1987). Worked example: for $y_0 / H = 0.40$, FVM captures the flat rigid plug core and matches analytical plug velocity within $0.15\%$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
plug_halfwidth_y0,u_plug_fvm,u_plug_exact,rel_l2_err
0.4,0.4506309596150192,0.44999999999999996,0.0007356906307522457
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
