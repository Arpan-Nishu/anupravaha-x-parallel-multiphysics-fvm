# Packed-Bed Ergun Pressure-Drop & Schumann Two-Phase Thermocline Storage Solver (`anupravaha-63-ergun-packed-bed-schumann-thermal-storage`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Sensible/Latent Porous Thermal Energy Storage & Industrial Packed-Bed Heat Transfer
- **Topics:** `thermal-energy-storage,packed-bed,schumann-model,ergun-equation,porous-media,heat-transfer`

## Mathematical Formulation & Worked Example
$$\frac{\Delta P}{L} = \frac{150\mu(1-\varepsilon)^2}{\varepsilon^3 d_p^2}u_s + \frac{1.75\rho_f(1-\varepsilon)}{\varepsilon^3 d_p}u_s^2, \qquad \varepsilon(\rho c)_f\!\left(\frac{\partial T_f}{\partial t} + \frac{u_s}{\varepsilon}\frac{\partial T_f}{\partial x}\right) = h_v(T_s - T_f) = -(1-\varepsilon)(\rho c)_s\frac{\partial T_s}{\partial t}$$
where $\varepsilon$ denotes bed void fraction, $d_p$ denotes pebble diameter, $u_s$ denotes superficial velocity, and $h_v$ denotes volumetric interstitial heat-transfer coefficient (Schumann, 1929; Ergun, 1952). Worked example: implicit coupled two-phase FVM charging conserves cumulative fluid-to-rock enthalpy to $< 10^{-12}$ relative error.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
ergun_dP_Pa,stored_energy_MJ_m2,energy_balance_rel_err,Ts_inlet_K
247.02421635806965,15.526349999988955,7.118824653274268e-13,472.1775197737766
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
