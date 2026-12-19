# High-Temperature Solid Oxide Fuel Cell (SOFC) Nernst Depletion & Thermal FVM (`anupravaha-61-sofc-solid-oxide-nernst-thermal-channel`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Electrochemical-Thermal Multiphysics Energy Conversion Modeling
- **Topics:** `solid-oxide-fuel-cell,sofc,nernst-equation,electrochemical-heat-transfer,clean-energy,fvm`

## Mathematical Formulation & Worked Example
$$E_{\mathrm{Nernst}}(x) = E^0(T) + \frac{R_g T(x)}{2F}\ln\!\left(\frac{y_{\mathrm{H_2}}(x)\,\sqrt{y_{\mathrm{O_2}}(x)}}{y_{\mathrm{H_2O}}(x)}\right), \qquad \frac{d\dot{n}_{\mathrm{H_2}}}{dx} = -\frac{W_{\mathrm{ch}}\,j(x)}{2F}$$
where $y_{\mathrm{H_2}}(x) + y_{\mathrm{H_2O}}(x) \equiv 1$ along the anode channel at $T \approx 1023\,\mathrm{K}$ and exothermic irreversible heat $q''(x) = j(x)\left(-\frac{\Delta H}{2F} - V_{\mathrm{cell}}\right)$ drives axial temperature rise (Singhal & Kendall, 2003). Worked example: co-flow FVM conserves total $\mathrm{H_2} + \mathrm{H_2O}$ molar flux to $< 10^{-15}$ while capturing axial Nernst depletion at $76\%$ fuel utilization.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
fuel_utilization,T_rise_K,E_in_V,E_out_V,molar_conservation_err
0.3918461860064037,51.72051883701545,1.0977260892035672,0.9692089104090741,3.3881317890172014e-16
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
