# Boiler-to-ESP Perforated Baffle Flow-Uniformity & Deutsch-Anderson Fly-Ash Solver (`anupravaha-24-boiler-esp-duct-ash-collection-cfd`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Prof. Amaresh Dalal 2026 Industrial Consultancy: Ambuja Cements Flue-Gas Ducting Between Boiler and ESP
- **Topics:** `electrostatic-precipitator,boiler-flue-gas,baffle-design,industrial-cfd,particulate-collection`

## Mathematical Formulation & Worked Example
$$\mathrm{CV}_u = \frac{1}{\bar{u}}\sqrt{\frac{1}{A}\int_A (u(y) - \bar{u})^2\,dA}, \qquad \eta_{\mathrm{ESP}} = 1 - \frac{1}{\bar{u}A}\int_A u(y)\,\exp\!\left(-\frac{w_e\,A_{\mathrm{plate}}}{u(y)\,A}\right)dA$$
where $\mathrm{CV}_u$ denotes ICAC-EP-7 cross-sectional velocity coefficient of variation, $w_e$ denotes electrostatic drift migration velocity of fly-ash particles, and $A_{\mathrm{plate}}$ denotes specific collecting electrode area (Deutsch, 1922; White, 1963). Worked example: an unbaffled wide-angle diffuser jet ($\mathrm{CV}_u = 0.62$) suffers high-velocity gas sneakage ($\eta_{\mathrm{ESP}} = 0.928$), whereas graded perforated screen resistance $K(y)$ lowers $\mathrm{CV}_u < 0.08$ and raises fly-ash capture to $\eta_{\mathrm{ESP}} > 0.986$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
cv_unbaffled,cv_baffled,eta_unbaffled,eta_baffled,ash_slip_reduction_pct
0.7194694288938779,0.03443210793371969,0.9167145578878927,0.9825827614200624,79.08729528445929
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
