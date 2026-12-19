# 2D Spectral Fourier Neural Operator (FNO-2D) & Physics-Residual SciML Flow Surrogate (`anupravaha-15-fourier-neural-operator-cfd-sciml`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** MIT-Caltech SciML Operator Learning Extension for Rapid Parametric CFD Inference (Li et al., ICLR 2021; Rasmik & Dalal, 2025)
- **Topics:** `fourier-neural-operator,sciml,neural-operators,scientific-machine-learning,cfd,pde-surrogate`

## Mathematical Formulation & Worked Example
$$v_{l+1}(\mathbf{x}) = \sigma\!\left(\mathbf{W}_l v_l(\mathbf{x}) + \mathcal{F}^{-1}\!\left(\mathbf{R}_{\theta,l}\cdot\mathcal{F}(v_l)\right)(\mathbf{x})\right), \qquad (\mathbf{R}_{\theta}\cdot\widehat{v})_{k_x, k_y} = \sum_{c} R_{k_x, k_y, c}\,\widehat{v}_{k_x, k_y, c}$$
where $\mathcal{F}$ and $\mathcal{F}^{-1}$ denote two-dimensional Fast Fourier Transform and inverse transform, $\mathbf{R}_{\theta,l}$ denotes truncated low-wavenumber spectral multiplier tensor ($|k_x|, |k_y| \le k_{\max}$), and $\mathbf{W}_l$ denotes local pointwise channel bypass (Li et al., 2021). Worked example: retaining $k_{\max} = 6$ Fourier modes resolves parametric variable-source Darcy/thermal PDE fields on a $32 \times 32$ mesh with test $R^2 > 0.996$ at sub-millisecond latency.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
modes_kmax,test_r2,test_rel_l2,infer_ms_per_field
6,0.9999999999999967,5.8084742380973136e-08,0.026052062821690924
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
