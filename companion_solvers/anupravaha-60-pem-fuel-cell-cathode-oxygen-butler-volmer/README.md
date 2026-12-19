# PEM Fuel Cell Cathode Porous GDL Oxygen Diffusion & Polarization FVM Solver (`anupravaha-60-pem-fuel-cell-cathode-oxygen-butler-volmer`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Electrochemical Fuel-Cell Transport Complement to Prof. Dalal's VRFB & MFC Projects
- **Topics:** `pem-fuel-cell,porous-gdl,electrochemistry,butler-volmer,clean-energy,cfd`

## Mathematical Formulation & Worked Example
$$D_{\mathrm{eff}}\frac{d^2 c_{\mathrm{O_2}}}{dx^2} = 0, \qquad j_{\mathrm{lim}} = \frac{4 F D_{\mathrm{eff}}\,c_{\mathrm{O_2,ch}}}{\delta_{\mathrm{GDL}}}, \qquad V_{\mathrm{cell}}(j) = E_{\mathrm{rev}} - \frac{R_g T}{\alpha_c F}\ln\!\left(\frac{j}{j_0}\right) - j R_{\Omega} + \frac{R_g T}{4F}\ln\!\left(1 - \frac{j}{j_{\mathrm{lim}}}\right)$$
where $D_{\mathrm{eff}} = \varepsilon^{1.5} D_{\mathrm{O_2}}$ denotes Bruggeman porous Gas Diffusion Layer (`GDL`) diffusivity and $j_{\mathrm{lim}}$ denotes mass-transport limiting current density (O'Hayre et al., 2016). Worked example: FVM across the $220\,\mu\mathrm{m}$ GDL reproduces linear catalyst-layer $\mathrm{O}_2$ starvation $c_{\mathrm{CL}}/c_{\mathrm{ch}} = 1 - j/j_{\mathrm{lim}}$ to $< 10^{-14}$ and locates peak power density $> 0.72\,\mathrm{W\,cm^{-2}}$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
j_lim_A_cm2,max_power_W_cm2,gdl_conc_rel_err
19.831353629229877,0.968163516083544,5.0576826677368244e-15
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
