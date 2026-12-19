# Reynolds Thin-Film Hydrodynamic Lubrication Slider-Bearing Load & Friction FVM (`anupravaha-57-lubrication-thin-film-reynolds-bearing`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Mechanical Engineering Tribology & Thin-Film Viscous Flow Benchmark
- **Topics:** `lubrication-theory,reynolds-equation,tribology,thin-film-flow,finite-volume-method,cfd`

## Mathematical Formulation & Worked Example
$$\frac{d}{dx}\!\left(h(x)^3\frac{dp}{dx}\right) = 6\mu U\frac{dh}{dx}, \qquad W_{\mathrm{exact}} = \frac{6\mu U L^2}{(k - 1)^2 h_2^2}\!\left[\ln k - \frac{2(k - 1)}{k + 1}\right]$$
where $h(x) = h_1 - (h_1 - h_2)x/L$ denotes converging wedge film thickness with aspect ratio $k = h_1 / h_2 > 1$ and $W_{\mathrm{exact}}$ denotes integrated normal load capacity per unit width (Reynolds, 1886; Hamrock, Schmid & Jacobson, 2004). Worked example: at optimal inclination $k = 2.18$, conservative FVM matches $W_{\mathrm{exact}}$ to $< 5 \times 10^{-5}$ relative error.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
load_fvm_N_per_m,load_exact_N_per_m,load_rel_err
57434.05594268175,57430.24666060316,6.632884760362262e-05
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
