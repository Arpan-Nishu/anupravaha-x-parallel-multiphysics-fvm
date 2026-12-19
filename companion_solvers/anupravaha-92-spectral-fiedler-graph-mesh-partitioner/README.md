# METIS-Style Dual-Graph Laplacian Fiedler Eigenvector Unstructured Mesh Partitioner (`anupravaha-92-spectral-fiedler-graph-mesh-partitioner`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Topology-Optimal Graph Partitioning Minimizing MPI Halo Edge-Cuts on Irregular Domains
- **Topics:** `graph-partitioning,fiedler-vector,spectral-bisection,metis,mpi-domain-decomposition,hpc-cfd`

## Mathematical Formulation & Worked Example
$$\mathbf{L}_{\mathcal{G}} = \mathbf{D} - \mathbf{A}_{\mathcal{G}}, \qquad \mathbf{L}_{\mathcal{G}}\,\mathbf{v}_2 = \lambda_2\,\mathbf{v}_2\;\;(\lambda_2 > 0), \qquad \mathrm{Part}(i) = \mathbb{I}\!\left(v_{2,i} \ge \mathrm{median}(\mathbf{v}_2)\right)$$
where $\mathbf{L}_{\mathcal{G}}$ denotes the unstructured FVM cell-adjacency dual-graph Laplacian and Fiedler's algebraic-connectivity eigenvector $\mathbf{v}_2$ locates narrow geometric bottlenecks automatically without Cartesian coordinate assumptions (Fiedler, 1973; Simon, 1991). Worked example: on a dumbbell-neck unstructured duct mesh, Fiedler spectral bisection cuts right across the narrow neck, reducing MPI halo cut faces by $> 65\%$ compared with coordinate-unaware index or horizontal bisection!

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
n_cells,cuts_cad_index,cuts_y_coord,cuts_fiedler,imbalance_cells
208,185,24,2,0
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
