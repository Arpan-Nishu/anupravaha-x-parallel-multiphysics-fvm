# Taylor-Melcher Leaky-Dielectric Electrohydrodynamic (EHD) Droplet Deformation Solver (`anupravaha-06-leaky-dielectric-ehd-droplet-solver`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Prof. Amaresh Dalal's Two-Phase Unstructured Electrohydrodynamics (EHD) Solver & Droplet Coalescence Publications
- **Topics:** `electrohydrodynamics,leaky-dielectric,multiphase-flow,droplet-dynamics,cfd`

## Mathematical Formulation & Worked Example
$$\Phi_T(R, S, \lambda_\mu) = R^2 + 1 - 2S + \frac{3}{5}(R - S)\frac{2 + 3\lambda_\mu}{1 + \lambda_\mu}, \qquad D = \frac{9}{16}\frac{\mathrm{Ca}_E}{(2 + R)^2}\Phi_T$$
where $R = \sigma_{\mathrm{in}}/\sigma_{\mathrm{out}}$ denotes conductivity ratio, $S = \varepsilon_{\mathrm{in}}/\varepsilon_{\mathrm{out}}$ denotes permittivity ratio, $\lambda_\mu = \mu_{\mathrm{in}}/\mu_{\mathrm{out}}$ denotes viscosity ratio, $\mathrm{Ca}_E = \varepsilon_{\mathrm{out}} E_\infty^2 a / \gamma$ denotes electric capillary number, and $D$ denotes Taylor's (1966) steady deformation parameter (Taylor, 1966; Saville, 1997). Worked example: at $(R, S, \lambda_\mu) = (0.2, 2.0, 1.0)$ and $\mathrm{Ca}_E = 0.15$, $\Phi_T = -5.66$ and $D = -0.0989$ (oblate flattening).

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
regime,R,S,phi_T,tangential_vel_theta45,deformation_Ca0p2
Prolate,5.0,2.0,26.5,-0.027551020408163266,0.060841836734693885
Zero_Circulation,2.0,2.0,1.0,-0.0,0.00703125
Oblate,0.2,2.0,-5.66,0.16735537190082644,-0.13155991735537187
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
