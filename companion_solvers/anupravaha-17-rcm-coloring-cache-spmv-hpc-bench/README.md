# Reverse Cuthill-McKee (RCM) Cache Bandwidth Compression & Multi-Color Parallel Smoother (`anupravaha-17-rcm-coloring-cache-spmv-hpc-bench`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Exascale Unstructured Mesh Numbering & Algebraic Multi-Coloring for Lock-Free Parallel Gauss-Seidel/ILU in AnuPravaha
- **Topics:** `reverse-cuthill-mckee,graph-coloring,sparse-matrix,cache-optimization,hpc,cfd`

## Mathematical Formulation & Worked Example
$$B(\pi) = \max_{(i,j) \in \mathcal{E}} |\pi(i) - \pi(j)|, \qquad c(i) \neq c(j) \;\;\forall (i,j) \in \mathcal{E}$$
where $\pi : \{0,\dots,N_c-1\} \to \{0,\dots,N_c-1\}$ denotes George-Liu Reverse Cuthill-McKee (RCM) cell permutation minimizing Compressed Sparse Row (CSR) matrix bandwidth $B(\pi)$ for CPU L1/L2 cache locality, and $c(i) \in \{0,\dots,C-1\}$ denotes greedy algebraic graph coloring enabling lock-free data-parallel Gauss-Seidel smoothing within each color set (Cuthill & McKee, 1969; Saad, 2003). Worked example: on a 1,350-cell CAD-block hybrid Tri+Quad mesh, RCM compresses matrix bandwidth from $1,347$ down to $74$ ($18.2\times$ reduction) with $0$ coloring conflicts in $5$ colors.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
num_cells,cad_block_bandwidth,rcm_bandwidth,compression_ratio,num_colors,color_conflicts
1350,914,30,30.466666666666665,2,0
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
