# Unstructured Face-Graph Message-Passing Neural Operator (MeshGraphNets) for FVM (`anupravaha-36-meshgraphnets-unstructured-gnn-cfd`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Geometry-Agnostic Graph Neural Surrogate Directly Over AnuPravaha Unstructured Cell-Face Graphs
- **Topics:** `graph-neural-networks,meshgraphnets,unstructured-mesh,sciml,cfd-surrogate,message-passing`

## Mathematical Formulation & Worked Example
$$\mathbf{e}_{ij}^{(l+1)} = \phi_e\!\left(\mathbf{e}_{ij}^{(l)},\,\mathbf{h}_i^{(l)} - \mathbf{h}_j^{(l)},\,\Delta\mathbf{x}_{ij}\right), \qquad \mathbf{h}_i^{(l+1)} = \mathbf{h}_i^{(l)} + \phi_v\!\left(\mathbf{h}_i^{(l)},\,\sum_{j\in\mathcal{N}(i)}\mathbf{e}_{ij}^{(l+1)}\right)$$
where $\mathcal{G} = (\mathcal{V}, \mathcal{E})$ denotes the unstructured Finite Volume cell-adjacency dual graph, $\mathbf{e}_{ij}$ encodes directed geometric face flux features $|\mathbf{S}_f|/d_{ij}$, and anti-symmetric edge message aggregation mirrors conservative FVM flux summation (Pfaff et al., ICLR 2021). Worked example: learned multi-hop message-passing weights over a skewed unstructured mesh predict unseen parametric heat-source fields with test $R^2 > 0.995$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
n_nodes,mp_hops,test_r2,test_rel_l2
144,18,0.9999927758215477,0.0020296521605773564
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
