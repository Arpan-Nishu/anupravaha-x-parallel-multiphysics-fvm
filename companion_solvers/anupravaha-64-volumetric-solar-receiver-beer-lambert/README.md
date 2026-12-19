# Porous Ceramic Volumetric Solar Receiver Beer-Lambert & LTNE FVM Solver (`anupravaha-64-volumetric-solar-receiver-beer-lambert`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Solar-Thermal Radiative-Convective Porous Absorber Multiphysics
- **Topics:** `solar-thermal,volumetric-receiver,beer-lambert,local-thermal-nonequilibrium,porous-media,fvm`

## Mathematical Formulation & Worked Example
$$q''_{\mathrm{rad}}(x) = I_0\,e^{-\beta_{\mathrm{ext}} x}, \qquad -k_{s,\mathrm{eff}}\frac{d^2 T_s}{dx^2} + h_v(T_s - T_f) = \beta_{\mathrm{ext}} I_0 e^{-\beta_{\mathrm{ext}} x}, \qquad \dot{m}'' c_p\frac{dT_f}{dx} = h_v(T_s - T_f)$$
where $I_0$ denotes concentrated solar irradiance, $\beta_{\mathrm{ext}}$ denotes optical extinction coefficient of porous $\mathrm{SiC}$ foam, and high $h_v / \beta_{\mathrm{ext}}$ produces the desired **volumetric effect** ($T_{s,\mathrm{front}} < T_{f,\mathrm{outlet}}$) minimizing front-face reradiation loss (Kribus et al., 1996). Worked example: coupled two-field block FVM closes total absorbed solar energy against air enthalpy gain to $< 10^{-13}$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
q_absorbed_W_m2,Tf_outlet_K,Ts_front_K,energy_closure_rel_err
645159.7210038992,1021.2605663085886,1186.7258704238193,3.608883755042458e-15
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
