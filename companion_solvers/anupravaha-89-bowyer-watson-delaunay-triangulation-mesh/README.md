# Bowyer-Watson Incremental Unstructured 2D Delaunay Mesh Generator & Verifier (`anupravaha-89-bowyer-watson-delaunay-triangulation-mesh`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Native Unstructured Triangular Mesh Generation Front-End for AnuPravaha
- **Topics:** `delaunay-triangulation,bowyer-watson,mesh-generation,unstructured-mesh,computational-geometry,cfd`

## Mathematical Formulation & Worked Example
$$\det\begin{pmatrix}x_A - x_P & y_A - y_P & (x_A - x_P)^2 + (y_A - y_P)^2 \\ x_B - x_P & y_B - y_P & (x_B - x_P)^2 + (y_B - y_P)^2 \\ x_C - x_P & y_C - y_P & (x_C - x_P)^2 + (y_C - y_P)^2\end{pmatrix} > 0 \iff P \in \mathrm{Circumcircle}(\triangle ABC)$$
where positive orientation $(A,B,C)$ and exact incircle determinant guide incremental cavity retriangulation guaranteeing the global **Empty-Circumcircle Delaunay Criterion** (Bowyer, 1981; Watson, 1981). Worked example: triangulating 85 scattered boundary + interior points partitions $[0, 1]^2$ with exact area sum $1.000000$ (`< 10^{-14}`) and `0` empty-circumcircle violations across all triangles!

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
n_points,n_triangles,area_err,delaunay_violations
85,132,4.440892098500626e-16,0
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
