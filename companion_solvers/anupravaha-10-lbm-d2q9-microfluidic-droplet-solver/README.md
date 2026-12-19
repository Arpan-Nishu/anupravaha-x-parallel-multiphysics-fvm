# Shan-Chen Multiphase D2Q9 Lattice Boltzmann (LBM) Microfluidic Droplet & Young-Laplace Solver (`anupravaha-10-lbm-d2q9-microfluidic-droplet-solver`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Prof. Amaresh Dalal's IITG Start-Up Grant & Pitambar Randive (2014) PhD Thesis on Mesoscopic Capillarity-Wettability LBM
- **Topics:** `lattice-boltzmann,lbm,d2q9,microfluidics,multiphase,surface-tension`

## Mathematical Formulation & Worked Example
$$f_i(\mathbf{x} + \mathbf{e}_i \Delta t, t + \Delta t) - f_i(\mathbf{x}, t) = -\frac{1}{\tau}\!\left(f_i - f_i^{\mathrm{eq}}\right), \qquad \mathbf{F}_{\mathrm{SC}}(\mathbf{x}) = -G\,\psi(\mathbf{x})\sum_{i=1}^{8} w_i\,\psi(\mathbf{x} + \mathbf{e}_i)\,\mathbf{e}_i$$
where $f_i$ denotes D2Q9 discrete particle distribution along lattice velocity $\mathbf{e}_i$, $\tau$ denotes Bhatnagar-Gross-Krook relaxation time ($\nu = c_s^2(\tau - 1/2)$), $G < 0$ denotes Shan-Chen cohesive interaction strength, and $\psi(\rho) = \rho_0(1 - \exp(-\rho/\rho_0))$ denotes pseudopotential producing non-ideal equation of state $p = \rho c_s^2 + \frac{1}{2} G c_s^2 \psi^2$ and Young-Laplace droplet pressure jump $\Delta p = \sigma / R$ (Shan & Chen, 1993; Randive & Dalal, 2014). Worked example: at $G = -5.0$ ($\rho_0 = 1$), liquid and vapor coexist at $\rho_l \approx 1.93$ and $\rho_v \approx 0.16$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
r0,rho_liquid,rho_vapor,delta_p,sigma_est
10.0,2.003144298934223,0.1631086032557498,0.00857095358520802,0.0857095358520802
14.0,1.984478642632509,0.16158290755313356,0.006193986395422409,0.08671580953591372
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
