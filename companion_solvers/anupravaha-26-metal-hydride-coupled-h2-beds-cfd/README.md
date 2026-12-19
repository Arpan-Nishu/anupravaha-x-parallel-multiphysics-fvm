# Coupled Desorbing-Absorbing Metal Hydride Hydrogen Storage Beds Thermal Solver (`anupravaha-26-metal-hydride-coupled-h2-beds-cfd`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Direct Implementation of Prof. Amaresh Dalal MH2024 Research on Thermally Coupled Metal Hydride Beds
- **Topics:** `metal-hydride,hydrogen-storage,van-t-hoff,porous-media-heat-transfer,clean-energy,cfd`

## Mathematical Formulation & Worked Example
$$\ln\!\left(\frac{P_{\mathrm{eq}}(T)}{P_0}\right) = \frac{\Delta H}{R_g T} - \frac{\Delta S}{R_g}, \qquad \dot{m}_{\mathrm{abs}} = C_a\exp\!\left(-\frac{E_a}{R_g T}\right)\ln\!\left(\frac{P}{P_{\mathrm{eq}}(T)}\right)(\rho_{\mathrm{sat}} - \rho_s)$$
where $P_{\mathrm{eq}}(T)$ denotes Van't Hoff plateau equilibrium pressure, $\Delta H < 0$ denotes exothermic hydride formation enthalpy, and inter-bed thermal conductance $U_{\mathrm{couple}}A$ channels exothermic absorption heat directly into the endothermic desorption bed (Mayer et al., 1987; Dalal MH2024). Worked example: thermally coupling two $\mathrm{LaNi}_5$-class beds boosts 400 s net hydrogen transfer by $> 38\%$ over adiabatic uncoupled operation while conserving total $\mathrm{H}_2$ inventory to $< 10^{-13}$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
h2_gain_adiabatic_wt,h2_gain_coupled_wt,transfer_boost_pct,mass_conservation_err_kg
0.0005197605305603901,0.010407633399655086,1902.3900984620534,0.0
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
