# Hydro-Turbine Runner Blade Cascade Euler Velocity-Triangle & Vortex-Panel Solver (`anupravaha-25-hydro-turbine-runner-cascade-cfd`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Prof. Amaresh Dalal BHEL Corporate R&D Consultancy: CFD Flow Simulation of Hydro-Turbine Components
- **Topics:** `hydro-turbine,turbomachinery,blade-cascade,vortex-panel-method,euler-head,cfd`

## Mathematical Formulation & Worked Example
$$H_{\mathrm{Euler}} = \frac{U_1 V_{u1} - U_2 V_{u2}}{g}, \qquad \sum_{j=1}^{M} A_{ij}\,\gamma_j = -\mathbf{U}_\infty\cdot\mathbf{n}_i, \qquad C_L = \frac{2\Gamma}{U_\infty c}$$
where $U_{1,2}$ and $V_{u1,2}$ denote peripheral runner speeds and tangential whirl velocities across the runner, $\gamma_j$ denotes discrete cambered hydrofoil vortex-sheet panel strength enforcing flow tangency at $3c/4$ collocation points (automatically satisfying the Kutta condition), and $\Gamma = \sum_j \gamma_j \Delta s_j$ denotes bound circulation (Katz & Plotkin, 2001). Worked example: for a parabolic-camber runner section ($f/c = 0.04$, $\alpha = 5^\circ$), discrete lump-vortex panel lift matches thin-airfoil theory $C_L = 2\pi(\alpha + 2f/c)$ within $0.5\%$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
cl_panel,cl_thin_hydrofoil,cl_rel_err,euler_runner_head_m
1.0467820498070335,1.0509661801904424,0.003981222671362013,17.729547773725336
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
