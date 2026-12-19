# Quadtree Adaptive Mesh Refinement (AMR) with Gradient-Jump Error Indicator (`anupravaha-42-quadtree-amr-kelly-error-estimator`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Dynamic Local Mesh Adaptation for Sharp Interfacial, Thermal, and Boundary-Layer Fronts
- **Topics:** `adaptive-mesh-refinement,quadtree,error-estimation,unstructured-cfd,multiscale,scientific-computing`

## Mathematical Formulation & Worked Example
$$\eta_K^2 = \frac{h_K}{24}\sum_{f\subset\partial K} \llbracket \nabla u_h \cdot \mathbf{n}_f \rrbracket^2\,|f|, \qquad \text{refine } K \iff \eta_K \ge \theta_{\mathrm{ref}}\,\max_{K'} \eta_{K'}$$
where $\eta_K$ denotes Kelly face-flux-jump a-posteriori error indicator on quadtree leaf cell $K$ of width $h_K$ and $\theta_{\mathrm{ref}}$ denotes Dörfler/bulk refinement threshold (Kelly et al., 1983; Berger & Colella, 1989). Worked example: across 4 adaptive quadtree levels resolving a steep internal $\tanh$ front ($\delta = 0.03$), AMR achieves the same $L_2$ accuracy as a uniform $64\times 64$ ($4{,}096$-cell) grid using $< 28\%$ of the leaf cells ($> 3.6\times$ DOF compression).

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
n_amr_leaves,n_uniform_fine,cell_compression_x,amr_l2_err,uniform_64_l2_err,uniform_16_l2_err
718,4096,5.704735376044568,0.01111500886052178,0.010352690728536703,0.09047168581951123
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
