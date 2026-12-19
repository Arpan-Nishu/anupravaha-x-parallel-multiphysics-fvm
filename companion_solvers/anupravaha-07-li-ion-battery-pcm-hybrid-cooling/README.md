# Hybrid Li-Ion Battery Pack Thermal Management: Enthalpy-Porosity PCM & Microchannel Solver (`anupravaha-07-li-ion-battery-pcm-hybrid-cooling`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Prof. Amaresh Dalal's SERB MATRICS Grant (2023-2026): Hybrid Cooling System Design for Li-Ion Battery Pack Systems
- **Topics:** `battery-thermal-management,phase-change-material,li-ion-battery,heat-transfer,cfd`

## Mathematical Formulation & Worked Example
$$\dot{q}_{\mathrm{Bernardi}} = \frac{I^2 R_{\mathrm{int}}}{V_{\mathrm{cell}}} - \frac{I\,T}{V_{\mathrm{cell}}}\frac{\partial U_{\mathrm{OCV}}}{\partial T}, \qquad c_{\mathrm{app}}(T) = c_p + L_f\,\frac{df_l}{dT}$$
where $I$ denotes discharge current ($\mathrm{A}$), $R_{\mathrm{int}}$ denotes internal ohmic resistance ($\Omega$), $V_{\mathrm{cell}}$ denotes 21700 cell volume ($\mathrm{m^3}$), $\partial U_{\mathrm{OCV}}/\partial T$ denotes entropic potential coefficient ($\mathrm{V\,K^{-1}}$), and $c_{\mathrm{app}}(T)$ denotes apparent specific heat across solidus-liquidus mushy interval $[T_s, T_l]$ (Bernardi et al., 1985; Brent, Voller & Reid, 1988). Worked example: for a $5\,\mathrm{Ah}$ 21700 cell at 3C ($I = 15\,\mathrm{A}$, $R_{\mathrm{int}} = 22\,\mathrm{m\Omega}$), ohmic heat $I^2 R_{\mathrm{int}} = 4.95\,\mathrm{W}$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
mode,peak_K,melt_frac
DryAir,314.0152663660571,0.0
PurePCM,307.1889046133391,0.13886965075839086
HybridPCMLiquid,303.7281045239974,0.04558560478084554
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
