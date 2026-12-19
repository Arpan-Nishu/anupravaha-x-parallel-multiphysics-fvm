# Double-Diffusive Thermosolutal Buoyancy-Ratio Natural Convection Solver (`anupravaha-69-double-diffusive-thermosolutal-convection`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Heat & Mass Buoyancy Natural Convection Extension of Prof. Dalal's Enclosure Research
- **Topics:** `double-diffusive-convection,thermosolutal,natural-convection,buoyancy-ratio,heat-mass-transfer,cfd`

## Mathematical Formulation & Worked Example
$$\nu\frac{d^2 v}{dx^2} + g\beta_T\!\left[(T - T_0) - N_B(C - C_0)\right] = 0, \qquad N_B = \frac{\beta_C\,\Delta C}{\beta_T\,\Delta T}$$
where $N_B$ denotes solutal-to-thermal buoyancy ratio: aiding thermosolutal convection ($N_B = -1$) doubles buoyant shear velocity relative to pure thermal convection ($N_B = 0$), whereas equal opposing buoyancy ($N_B = +1$) produces exact hydrostatic cancellation $v(x) \equiv 0$ (Turner, 1974; Trevisan & Bejan, 1985). Worked example: vertical thermosolutal slot FVM verifies exact velocity cancellation (`< 10^{-15}`) at $N_B = +1$ and exact $2.0000\times$ aiding amplification at $N_B = -1$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
vmax_pure_thermal,vmax_aiding,vmax_opposing_cancel,max_fvm_err
0.9622774218750071,1.9245548437500142,0.0,9.351562500009569e-05
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
