# 64-Bit Morton Z-Order Space-Filling Curve (SFC) O(N log N) Cache & AMR Ordering (`anupravaha-93-morton-hilbert-sfc-cache-mesh-ordering`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Ultra-Fast O(N log N) Geometric Cache Locality & Dynamic Load-Balancing Ordering
- **Topics:** `space-filling-curves,morton-code,z-order,cache-locality,high-performance-computing,amr-cfd`

## Mathematical Formulation & Worked Example
$$\mathcal{Z}(I_x, I_y, I_z) = \sum_{b=0}^{20}\!\left[\mathrm{bit}_b(I_x)\,2^{3b} + \mathrm{bit}_b(I_y)\,2^{3b+1} + \mathrm{bit}_b(I_z)\,2^{3b+2}\right]$$
where 64-bit bit-interleaving maps 3D unstructured cell centroids $(x, y, z)\in[0,1]^3$ onto a locality-preserving 1D curve in $O(N\log N)$ time without graph traversal, enabling instant MPI range-slicing and L1/L2 cache reuse (Morton, 1966; Burstedde et al., `p4est`, 2011). Worked example: Morton Z-ordering reduces mean 3D face-neighbor memory stride across $4{,}096$ unstructured 3D cells by $> 14\times$ compared with multi-zone CAD numbering.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
n_cells_3d,mean_stride_cad,mean_stride_morton,stride_compression_x
4096,1368.001736111111,91.0,15.03298611111111
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
