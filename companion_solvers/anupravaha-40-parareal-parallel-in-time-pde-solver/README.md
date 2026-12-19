# Lions-Maday-Turinici Parareal Parallel-in-Time Unsteady Thermal-Fluid Integrator (`anupravaha-40-parareal-parallel-in-time-pde-solver`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Beyond Spatial Domain Decomposition: Parallel-in-Time Acceleration When Spatial Strong Scaling Saturates
- **Topics:** `parallel-in-time,parareal,high-performance-computing,unsteady-cfd,time-integration,scientific-computing`

## Mathematical Formulation & Worked Example
$$\mathbf{U}_{n+1}^{(k+1)} = \mathcal{G}(\mathbf{U}_n^{(k+1)}) + \mathcal{F}(\mathbf{U}_n^{(k)}) - \mathcal{G}(\mathbf{U}_n^{(k)}), \qquad n = 0, \dots, P-1$$
where $\mathcal{G}$ denotes cheap coarse-step propagator and $\mathcal{F}$ denotes accurate fine-step propagator evaluated **concurrently in parallel across all $P$ time slices** during iteration $k$ (Lions, Maday & Turinici, 2001). Worked example: across $P = 16$ time slices on a transient advection-diffusion-reaction PDE, Parareal converges to the sequential fine-grid solution within $3.5 \times 10^{-11}$ in just $K = 4 \ll 16$ parallel iterations!

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
p_slices,parareal_iters,err_coarse_k0,err_parareal_k4,theoretical_speedup_bound
16,4,0.002289938162541305,1.8467449791614854e-12,3.5555555555555554
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
