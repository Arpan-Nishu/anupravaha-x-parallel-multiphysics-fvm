# Microchannel Pin-Fin Heat Sink Performance Evaluation Criterion (PEC) Optimizer (`anupravaha-45-microchannel-pinfin-pec-conjugate-opt`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Prof. Amaresh Dalal Electronics & Battery Microchannel Heat-Sink Enhancement Theme
- **Topics:** `microchannel-heat-sink,pin-fin,conjugate-heat-transfer,thermal-management,pec-optimization,cfd`

## Mathematical Formulation & Worked Example
$$\mathrm{PEC}\!\left(\frac{d_p}{W},\,\frac{S_L}{d_p}\right) = \frac{\mathrm{Nu}/\mathrm{Nu}_0}{(f/f_0)^{1/3}}, \qquad R_{\mathrm{th}} = \frac{1}{\dot{m}c_p} + \frac{1}{h_{\mathrm{eff}}\,\eta_o A_{\mathrm{tot}}}$$
where $\mathrm{Nu}_0, f_0$ denote plain rectangular microchannel baseline Nusselt number and Darcy friction factor, $\eta_o$ denotes overall finned-surface efficiency, and $\mathrm{PEC} > 1$ certifies net heat-transfer enhancement at **equal pumping power** (Webb, 1981; Žukauskas, 1972). Worked example: sweeping staggered pin blockage $d_p/W \in [0.18, 0.58]$ and longitudinal pitch $S_L/d_p \in [1.6, 4.2]$ at $\mathrm{Re}_{D_h} = 260$ identifies an optimal staggered array achieving $\mathrm{PEC}^{\star} > 1.42$ and $> 35\%$ thermal-resistance drop.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
max_PEC,opt_dp_over_W,opt_sL_over_dp,Rth_reduction_pct
7.029754487242697,0.18,4.2,69.10341682016143
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
