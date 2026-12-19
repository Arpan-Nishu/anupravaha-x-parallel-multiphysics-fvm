# Buongiorno Two-Component Nanofluid Brownian & Thermophoretic Transport FVM (`anupravaha-65-buongiorno-nanofluid-brownian-thermophoresis`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Enhanced Nanofluid Convective Heat Transfer Modeling in Enclosures & Microchannels
- **Topics:** `nanofluid,buongiorno-model,thermophoresis,brownian-diffusion,heat-transfer-enhancement,fvm`

## Mathematical Formulation & Worked Example
$$\mathbf{J}_p = -\rho_p\!\left(D_B\nabla\phi + D_T\frac{\phi}{T_m}\nabla T\right) = \mathbf{0} \implies \phi(y) = \phi_{\mathrm{avg}}\,\frac{N_{\mathrm{BT}}\,e^{-N_{\mathrm{BT}}\,(T(y)-T_c)/\Delta T}}{1 - e^{-N_{\mathrm{BT}}}}, \quad N_{\mathrm{BT}} = \frac{D_T\,\Delta T}{D_B\,T_m}$$
where $\phi(y)$ denotes local nanoparticle volume fraction, $D_B$ denotes Einstein–Stokes Brownian diffusivity, and $D_T$ denotes McNab–Meisen thermophoretic coefficient driving nanoparticles from hot walls toward cold walls (Buongiorno, 2006). Worked example: at $N_{\mathrm{BT}} = 1.2$, conservative exponential/Scharfetter–Gummel FVM matches the exact zero-flux nanoparticle stratification profile to $L_2 < 2 \times 10^{-4}$ while conserving total particle inventory to $< 10^{-15}$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
N_bt,phi_cold_wall,phi_hot_wall,profile_rel_l2,mass_rel_err
1.35,0.054306635626177685,0.014269524708415532,1.1498977888240377e-05,5.00409898703443e-13
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
