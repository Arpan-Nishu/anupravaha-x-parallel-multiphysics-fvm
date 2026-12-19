# 3D Hybrid Wedge & Hexahedron Unstructured Polyhedral GCL & WLSQ FVM Solver (`anupravaha-21-3d-hybrid-wedge-hex-unstructured-fvm`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** 3D Extension of AnuPravaha Hybrid Unstructured Solver (Manik, Dalal & Natarajan, ICHMT 2017)
- **Topics:** `3d-cfd,unstructured-mesh,finite-volume-method,polyhedral-mesh,wedge-hexahedron,wlsq`

## Mathematical Formulation & Worked Example
$$\mathbf{S}_f = \frac{1}{2}\sum_{k=1}^{N_v(f)} (\mathbf{x}_{f,k} - \mathbf{x}_{f,c}) \times (\mathbf{x}_{f,k+1} - \mathbf{x}_{f,c}), \qquad \max_{P}\left\|\sum_{f\in\partial\Omega_P}\mathbf{S}_{f,P}\right\|_2 < 10^{-14}$$
where $\mathbf{x}_{f,c}$ denotes the vertex average of non-planar 3D polygonal face $f$, $\mathbf{S}_f$ denotes exact triangulated area-normal vector, and $P$ indexes mixed 6-node triangular-prism (`VTK_WEDGE`) and 8-node hexahedral (`VTK_HEXAHEDRON`) control volumes (Moukalled, Mangani & Darwish, 2016). Worked example: on a smoothly skewed 3D hybrid block of 96 Wedge + Hexahedron cells, closed-surface GCL residual is $< 10^{-14}$ and 3D $3\times 3$ Weighted Least-Squares gradient error on linear fields is $< 10^{-13}$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
n_cells_3d,max_gcl_3d,vol_err,wlsq3d_linear_err
96,2.1457344368072987e-17,4.440892098500626e-16,3.070725159912542e-15
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
