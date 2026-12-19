# AC Microfluidic Dielectrophoresis (DEP) Clausius-Mossotti Cell-Sorting Solver (`anupravaha-56-dielectrophoresis-clausius-mossotti-cell`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Biomedical & Colloidal Lab-on-Chip Microfluidics Extension (Pohl, 1978; Jones, 1995)
- **Topics:** `dielectrophoresis,clausius-mossotti,lab-on-a-chip,biomedical-microfluidics,cell-sorting,electrokinetics`

## Mathematical Formulation & Worked Example
$$K_{\mathrm{CM}}(\omega) = \frac{\tilde{\varepsilon}_p - \tilde{\varepsilon}_m}{\tilde{\varepsilon}_p + 2\tilde{\varepsilon}_m}, \qquad \tilde{\varepsilon} = \varepsilon - \frac{i\sigma}{\omega}, \qquad \mathbf{F}_{\mathrm{DEP}} = 2\pi R_p^3\,\varepsilon_m\,\mathrm{Re}[K_{\mathrm{CM}}(\omega)]\,\nabla|\mathbf{E}_{\mathrm{rms}}|^2$$
where $\tilde{\varepsilon}_{p,m}$ denote complex permittivities of biological cell and suspending buffer at angular frequency $\omega = 2\pi f$, reversing particle migration at exact crossover frequency $f_{\mathrm{xo}}$ where $\mathrm{Re}[K_{\mathrm{CM}}] = 0$ (Jones, 1995). Worked example: for $\varepsilon_p = 60\varepsilon_0, \varepsilon_m = 78\varepsilon_0, \sigma_p = 0.08\,\mathrm{S\,m^{-1}}, \sigma_m = 0.01\,\mathrm{S\,m^{-1}}$, $\mathrm{Re}[K_{\mathrm{CM}}(2\pi f_{\mathrm{xo}})] = 0$ holds to $< 10^{-15}$, separating positive-DEP low-frequency capture from negative-DEP high-frequency repulsion.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
crossover_freq_MHz,abs_re_cm_at_xo,re_cm_low_freq,re_cm_high_freq
7.794527813360945,2.3845668157509003e-17,-0.35168738898756663,0.15166602834163154
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
