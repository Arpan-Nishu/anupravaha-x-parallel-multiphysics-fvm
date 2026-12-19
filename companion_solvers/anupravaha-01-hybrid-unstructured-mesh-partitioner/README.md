# Hybrid Unstructured Mesh Generator, Skewness Analyzer & RCB Halo Partitioner (`anupravaha-01-hybrid-unstructured-mesh-partitioner`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** BRNS/DAE Hybrid Unstructured Grid Project; Manik, Parmananda, Kotoky, Borgohain, Dalal & Natarajan (ICHMT 2017)
- **Topics:** `cfd,finite-volume-method,unstructured-mesh,domain-decomposition,hpc,parallel-computing`

## Mathematical Formulation & Worked Example
$$\mathbf{S}_f = \mathbf{E}_f + \mathbf{T}_f, \qquad \mathbf{E}_f = \frac{\mathbf{S}_f \cdot \mathbf{S}_f}{\mathbf{d}_{PN} \cdot \mathbf{S}_f}\,\mathbf{d}_{PN}, \qquad \mathcal{G}_P = \left\|\sum_{f \in \partial\Omega_P} \mathbf{S}_f\right\|_2 = 0$$
where $\mathbf{S}_f$ denotes outward face area vector ($\mathrm{m}$), $\mathbf{d}_{PN} = \mathbf{x}_N - \mathbf{x}_P$ denotes owner-to-neighbor centroid vector ($\mathrm{m}$), $\mathbf{E}_f$ denotes over-relaxed orthogonal vector ($\mathrm{m}$), $\mathbf{T}_f$ denotes cross-diffusion skewness vector ($\mathrm{m}$), and $\mathcal{G}_P$ denotes cell Geometric Conservation Law (GCL) residual (Jasak, 1996; Manik et al., 2017). Worked example: for $\mathbf{S}_f = (0.04, 0.01)\,\mathrm{m}$ and $\mathbf{d}_{PN} = (0.04, 0.00)\,\mathrm{m}$, $\mathbf{E}_f = (0.0425, 0.0)\,\mathrm{m}$ and $\mathbf{T}_f = (-0.0025, 0.01)\,\mathrm{m}$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
num_cells,num_tri,num_quad,total_area,max_gcl_error,load_imbalance_pct
540,360,180,1.0000000000000002,0.0,0.0
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
