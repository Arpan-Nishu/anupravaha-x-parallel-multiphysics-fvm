# Advancing-Layer Wall-Normal Quad/Prism Boundary-Layer Hybrid Mesh Inflator (`anupravaha-90-advancing-front-prism-quad-boundary-layer`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Anisotropic Boundary-Layer Quad/Prism + Outer Triangle Hybrid Meshing for High-Re Bluff Bodies
- **Topics:** `boundary-layer-mesh,prism-layers,hybrid-mesh,advancing-layer,y-plus,cfd-meshing`

## Mathematical Formulation & Worked Example
$$\Delta n_k = \Delta n_1\,r^{k-1}, \qquad \delta_{\mathrm{BL}} = \Delta n_1\frac{r^K - 1}{r - 1}, \qquad \Delta n_1 = \frac{y_{\mathrm{target}}^+\,\nu}{u_\tau}$$
where $\Delta n_1$ denotes first-cell wall-normal height sized for $y^+ \le 1.0$, $r = 1.18$ denotes geometric stretching ratio across $K$ inflated prism/quad layers, and smoothed outward surface normals guarantee positive cell Jacobians around convex/concave body curvature (Pirzadeh, 1996). Worked example: inflating 18 quad layers + outer triangle Transition around an elliptical Micro-AUV hull cross-section achieves $y_1^+ = 0.85$ at $\mathrm{Re} = 5\times 10^5$ with `0` negative-area cells.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
n_inflated_quads,first_layer_y_plus,min_cell_area_m2
1152,0.85,7.269992498671973e-08
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
