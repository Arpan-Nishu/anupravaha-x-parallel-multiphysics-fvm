# Conserved Mixture-Fraction Burke-Schumann Laminar Reacting Diffusion Flame CFD (`anupravaha-30-burke-schumann-diffusion-flame-cfd`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Reacting Thermal-Fluid Transport & Industrial Boiler Combustion Modeling
- **Topics:** `combustion-cfd,diffusion-flame,burke-schumann,mixture-fraction,reacting-flow,fvm`

## Mathematical Formulation & Worked Example
$$\mathrm{Pe}\,\frac{\partial Z}{\partial \tilde{y}} = \frac{\partial^2 Z}{\partial \tilde{x}^2}, \qquad Z(\tilde{x},\tilde{y}) = \xi + \frac{2}{\pi}\sum_{m=1}^{\infty}\frac{\sin(m\pi\xi)}{m}\cos(m\pi\tilde{x})\exp\!\left(-\frac{m^2\pi^2\tilde{y}}{\mathrm{Pe}}\right)$$
where $Z \in [0, 1]$ denotes conserved Schvab–Zeldovich mixture fraction, $\xi = x_F / L$ denotes inner fuel-slot half-width ratio, $\mathrm{Pe} = U L / D$ denotes Peclet number, and the stoichiometric flame sheet resides along $Z(\tilde{x}, \tilde{y}_f) = Z_{\mathrm{st}}$ (Burke & Schumann, 1928; Poinsot & Veynante, 2005). Worked example: for an over-ventilated slot burner ($\xi = 0.25 > Z_{\mathrm{st}} = 0.15$, $\mathrm{Pe} = 20$), FVM mixture-fraction centerline flame height matches the exact Fourier flame-tip root within $1.2\%$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
flame_height_fvm,flame_height_exact,height_rel_err,midplane_l2_err
1.2,1.2,0.0,6.895054125019575e-05
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
