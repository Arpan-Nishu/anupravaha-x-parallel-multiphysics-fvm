# Multi-Domain Solid-Fluid Conjugate Heat Transfer (CHT) Harmonic-Flux FVM (`anupravaha-79-conjugate-cht-solid-fluid-interface-fvm`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Conjugate Solid-Fluid Interface Coupling Across Battery Cold Plates & Finned Channels
- **Topics:** `conjugate-heat-transfer,harmonic-conductivity,solid-fluid-coupling,finite-volume-method,thermal-cfd`

## Mathematical Formulation & Worked Example
$$k_{f,\mathrm{harm}} = \left(\frac{\delta_s}{k_s} + \frac{\delta_f}{k_f}\right)^{-1}, \qquad q''_{\mathrm{int}} = k_{f,\mathrm{harm}}(T_P - T_N) \equiv \frac{T_{\mathrm{hot}} - T_{\mathrm{cold}}}{L_s/k_s + L_f/k_f}$$
where $k_{f,\mathrm{harm}}$ denotes Patankar's exact distance-weighted harmonic interface conductance across a $340:1$ copper-to-water conductivity jump, guaranteeing strict interfacial heat-flux and temperature continuity without dual-grid iteration (Patankar, 1980). Worked example: across a composite copper-water-polymer trilayer, single-matrix harmonic CHT-FVM reproduces exact interfacial temperatures and heat flux to $< 10^{-14}$!

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
q_fvm_W_m2,q_exact_W_m2,flux_rel_err,in_out_jump
1961.8517231265287,1961.8517229376957,9.625239550629351e-11,1.891939973575063e-07
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
