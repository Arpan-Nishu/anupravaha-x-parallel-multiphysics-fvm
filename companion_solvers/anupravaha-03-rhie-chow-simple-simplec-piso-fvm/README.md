# Collocated Unstructured Rhie-Chow SIMPLE, SIMPLEC & PISO Pressure-Velocity Benchmark (`anupravaha-03-rhie-chow-simple-simplec-piso-fvm`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Dalal, Eswaran & Biswas (Numer. Heat Transf. Part B, 2008); Rhie & Chow (1983)
- **Topics:** `navier-stokes,simple-algorithm,piso,rhie-chow,incompressible-flow,cfd`

## Mathematical Formulation & Worked Example
$$d_f^{\mathrm{SIMPLE}} = \overline{\left(\frac{V}{\tilde{a}_P}\right)}_f \frac{A_f}{\Delta s_f}, \qquad d_f^{\mathrm{SIMPLEC}} = \overline{\left(\frac{V}{\tilde{a}_P + \sum_N a_N}\right)}_f \frac{A_f}{\Delta s_f}$$
where $\tilde{a}_P = a_P / \alpha_u$ denotes relaxed central momentum coefficient, $\sum_N a_N < 0$ denotes off-diagonal neighbor coefficients, $V$ denotes cell volume ($\mathrm{m^2}$), and $d_f^{\mathrm{SIMPLEC}} > d_f^{\mathrm{SIMPLE}}$ denotes Van Doormaal and Raithby's (1984) consistent pressure-correction conductance requiring no pressure under-relaxation ($\alpha_p = 1.0$). Worked example: for $\tilde{a}_P = 5.0$ and $\sum_N a_N = -3.5$, $V/(\tilde{a}_P + \sum_N a_N) = V/1.5 = 3.33\times$ larger pressure coupling than $V/5.0$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
grid_n,reynolds,kovasznay_lambda,div_l2,momentum_fvm_l2,observed_order
64,40.0,-0.9637405441957689,0.0007302953228782451,0.0006558312377157583,1.9842840483050843
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
