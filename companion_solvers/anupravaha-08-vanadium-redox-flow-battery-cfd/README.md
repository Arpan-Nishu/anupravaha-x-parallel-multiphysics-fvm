# All-Vanadium Redox Flow Battery (VRFB) Coupled Butler-Volmer & Thermo-Fluid Porous Solver (`anupravaha-08-vanadium-redox-flow-battery-cfd`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Prof. Amaresh Dalal's DST Fast-Track Grant & Sathisha H. M. (2015) PhD Thesis on VRFB Thermo-Electro-Hydrodynamics
- **Topics:** `vanadium-redox-flow-battery,electrochemistry,porous-media,butler-volmer,energy-storage`

## Mathematical Formulation & Worked Example
$$E_{\mathrm{Nernst}} = E_0^\circ + \frac{R_g T}{F}\ln\!\left(\frac{c_{\mathrm{V^{2+}}}\,c_{\mathrm{VO_2^+}}\,c_{\mathrm{H^+}}^2}{c_{\mathrm{V^{3+}}}\,c_{\mathrm{VO^{2+}}}}\right), \qquad j = i_0\!\left[\exp\!\left(\frac{\alpha_a F \eta}{R_g T}\right) - \exp\!\left(-\frac{\alpha_c F \eta}{R_g T}\right)\right]$$
where $E_0^\circ = 1.255\,\mathrm{V}$ denotes standard formal cell potential, $R_g = 8.314\,\mathrm{J\,mol^{-1}\,K^{-1}}$ denotes universal gas constant, $F = 96485\,\mathrm{C\,mol^{-1}}$ denotes Faraday's constant, $c_k$ denotes vanadium ion molar concentrations ($\mathrm{mol\,m^{-3}}$), $i_0$ denotes exchange current density ($\mathrm{A\,m^{-2}}$), and $\eta$ denotes activation overpotential ($\mathrm{V}$) (Shah, Watt-Smith & Walsh, 2008; Sathisha & Dalal, 2015). Worked example: at $50\%$ State-of-Charge ($c_{\mathrm{V^{2+}}} = c_{\mathrm{V^{3+}}}$) and $c_{\mathrm{H^+}} = 2000\,\mathrm{mol\,m^{-3}}$ ($2\,\mathrm{M}$), $E_{\mathrm{OCV}} \approx 1.39\,\mathrm{V}$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
current_density_A_m2,E_ocv_V,V_cell_V,power_density_W_m2,voltage_efficiency_pct
200.0,1.3747728571567024,1.3019499385461102,260.38998770922205,94.70291268615792
600.0,1.3747728571567024,1.1909198366861256,714.5519020116753,86.62666203267784
1000.0,1.3747728571567024,1.1011584341362572,1101.1584341362573,80.09748144240112
1400.0,1.3747728571567024,1.0195979122650896,1427.4370771711253,74.16482708087621
1800.0,1.3747728571567024,0.9422454810217818,1696.0418658392073,68.53826623916105
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
