# Coupled Conductive-Convective & P1 Spherical-Harmonics Participating-Media Radiation Solver (`anupravaha-11-p1-radiative-convective-fvm-solver`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Prof. Amaresh Dalal's Coupled Radiative-Convective & P1 Approximation Unstructured FVM Publications
- **Topics:** `radiative-heat-transfer,p1-approximation,participating-media,finite-volume,heat-transfer`

## Mathematical Formulation & Worked Example
$$\nabla\cdot\!\left(\frac{1}{3\kappa_a}\nabla G\right) - \kappa_a G = -4\kappa_a\sigma_{\mathrm{SB}} T^4, \qquad -\nabla\cdot\mathbf{q}_r = \kappa_a\!\left(G - 4\sigma_{\mathrm{SB}} T^4\right)$$
where $G$ denotes incident radiative intensity ($\mathrm{W\,m^{-2}}$), $\kappa_a$ denotes participating-medium absorption coefficient ($\mathrm{m^{-1}}$), $\sigma_{\mathrm{SB}} = 5.670374 \times 10^{-8}\,\mathrm{W\,m^{-2}\,K^{-4}}$ denotes Stefan-Boltzmann constant, $\mathbf{q}_r = -\frac{1}{3\kappa_a}\nabla G$ denotes $P_1$ radiative heat flux ($\mathrm{W\,m^{-2}}$), and Marshak's diffuse gray wall boundary condition enforces $\mathbf{q}_r\cdot\mathbf{n} = \frac{\epsilon_w}{2(2-\epsilon_w)}(4\sigma_{\mathrm{SB}}T_w^4 - G_w)$ (Modest, 2013; Dalal radiative-convective series). Worked example: for optical thickness $\tau_L = \kappa_a L = 2.0$ between black plates ($\epsilon_w = 1$), exact $P_1$ dimensionless radiative heat flux is $\Psi_r = 1 / (1 + \frac{3}{4}\tau_L) = 1 / 2.5 = 0.4000$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
tau_L,psi_rad_eq_sim,psi_rad_eq_exact,rad_eq_rel_err,coupled_mid_T_K
2.0,0.399999999999982,0.4,4.5102810375396984e-14,824.9063737344948
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
