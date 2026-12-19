# Fluid-Structure Interaction (FSI) Bluff-Cylinder VIV Wake-Oscillator & Newmark Solver (`anupravaha-75-fsi-vortex-induced-vibration-newmark-wake`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Elastically Mounted Bluff-Body Vortex-Induced Vibration Extension of De & Dalal (2006)
- **Topics:** `fluid-structure-interaction,vortex-induced-vibration,bluff-body,newmark-beta,lock-in,cfd`

## Mathematical Formulation & Worked Example
$$\ddot{Y} + 4\pi\zeta f_n\dot{Y} + (2\pi f_n)^2 Y = \frac{C_{L0}\,U_r^2 f_n^2}{2\pi m^*}\,q, \qquad \ddot{q} + \varepsilon\omega_s(q^2 - 1)\dot{q} + \omega_s^2 q = A_w\ddot{Y}$$
where $Y(t) = y/D$ denotes transverse cylinder displacement, $q(t)$ denotes Facchinetti–de Langre Van der Pol wake-lift variable at Strouhal frequency $\omega_s = 2\pi\mathrm{St}\,U_r f_n$, and $U_r = U/(f_n D)$ denotes reduced velocity triggering resonance lock-in around $U_r \approx 1/\mathrm{St} = 5.0$ (Facchinetti, de Langre & Biolley, 2004). Worked example: coupled Newmark-RK4 time integration captures $> 6\times$ lock-in vibration amplification at $U_r = 5.0$ relative to off-resonance $U_r = 2.2$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
amp_Ur2_2,amp_lockin_Ur5_0,amp_Ur9_0,lockin_gain_x
0.003807463343366671,0.5722419793864427,0.017740181387813518,150.29480989840587
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
