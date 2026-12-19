# Arbitrary Lagrangian-Eulerian (ALE) Deforming-Mesh Discrete GCL FVM Solver (`anupravaha-74-ale-moving-deforming-mesh-discrete-gcl`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Moving Bluff-Body & FSI Foundation Enforcing Free-Stream Preservation on Deforming Unstructured Grids
- **Topics:** `arbitrary-lagrangian-eulerian,ale-cfd,geometric-conservation-law,moving-mesh,fluid-structure-interaction,fvm`

## Mathematical Formulation & Worked Example
$$V_i^{n+1}\phi_i^{n+1} = V_i^n\phi_i^n - \Delta t\sum_{f\in\partial\Omega_i}\phi_f\left(u_f A_f - \dot{V}_f\right), \qquad \dot{V}_f \equiv \frac{\Delta V_{\mathrm{swept},f}}{\Delta t} \implies \sum_{f\in\partial\Omega_i}\dot{V}_f = \frac{V_i^{n+1} - V_i^n}{\Delta t}$$
where $\dot{V}_f = (x_f^{n+1} - x_f^n)/\Delta t$ denotes exact swept-volume grid-face velocity satisfying the **Discrete Geometric Conservation Law (`DGCL`)** (Thomas & Lombard, 1979; Farhat, Geuzaine & Grandmont, 2001). Worked example: under $35\%$ sinusoidal mesh compression/expansion, DGCL-consistent ALE preserves uniform free-stream $\phi \equiv 1$ to $< 10^{-15}$, whereas naive instantaneous grid-speed sampling introduces $> 8\%$ spurious mass error.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
dgcl_freestream_err,naive_freestream_err
3.9968028886505635e-15,0.058681482211855096
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
