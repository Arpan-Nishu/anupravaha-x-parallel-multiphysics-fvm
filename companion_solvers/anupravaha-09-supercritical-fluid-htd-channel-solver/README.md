# Supercritical Fluid Variable-Property Heat Transfer Enhancement & Deterioration (HTD) Solver (`anupravaha-09-supercritical-fluid-htd-channel-solver`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Prof. Amaresh Dalal's SERB CRG (2022-2025) & DST Clean Coal (2018-2023) Supercritical Forced-Flow Heat Transfer Grants
- **Topics:** `supercritical-co2,supercritical-water,heat-transfer-deterioration,thermal-hydraulics,cfd`

## Mathematical Formulation & Worked Example
$$\mathrm{Bo}^* = \frac{\mathrm{Gr}^*}{\mathrm{Re}_b^{2.7}\,\mathrm{Pr}_b^{0.5}}, \qquad \frac{\mathrm{Nu}}{\mathrm{Nu}_{\mathrm{DB}}} = \left(\frac{\rho_w}{\rho_b}\right)^{0.3}\left(\frac{\overline{c}_p}{c_{p,b}}\right)^n$$
where $\mathrm{Bo}^*$ denotes Jackson and Hall's (1979) supercritical buoyancy parameter governing upward-flow Heat Transfer Deterioration (HTD onset near $\mathrm{Bo}^* \approx 5.6 \times 10^{-7}$), $\rho_w$ and $\rho_b$ denote wall and bulk fluid densities ($\mathrm{kg\,m^{-3}}$) straddling the pseudo-critical temperature $T_{pc}$, and $\overline{c}_p = (h_w - h_b)/(T_w - T_b)$ denotes integrated pseudo-critical specific heat ($\mathrm{J\,kg^{-1}\,K^{-1}}$) (Jackson & Hall, 1979; Mokry et al., 2011; Dalal SERB CRG, 2022). Worked example: for supercritical $\mathrm{CO}_2$ at $8\,\mathrm{MPa}$ ($T_{pc} = 307.85\,\mathrm{K}$), peak $c_p$ rises $>12\times$ above liquid-like bulk $c_{p,b}$, enhancing heat transfer at moderate heat flux before wall density collapse triggers HTD at high $q_w''$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
qw_W_m2,Tw_K,h_W_m2K,Bo_star,htd_factor
10000.0,303.06140237133866,4851.066506489986,0.0003118458060575634,0.9999999999521403
38000.0,307.00245206746297,6330.746097246438,0.0017035944163201423,1.0
110000.0,335.5960080184123,3179.557593507812,0.002333824543690904,1.0
220000.0,375.37917781165027,2957.8170460166157,0.0021715422099835525,1.0
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
