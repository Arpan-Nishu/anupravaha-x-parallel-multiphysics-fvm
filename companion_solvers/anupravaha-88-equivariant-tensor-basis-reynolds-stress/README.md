# Pope Galilean- & Frame-Equivariant Tensor-Basis Neural Reynolds-Stress Closure (TBNN) (`anupravaha-88-equivariant-tensor-basis-reynolds-stress`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Physics-Invariant Machine-Learned Anisotropic RANS Turbulence Closure (Pope, 1975; Ling et al., JFM 2016)
- **Topics:** `turbulence-closure,tensor-basis-neural-network,equivariance,rans-turbulence,sciml,fluid-mechanics`

## Mathematical Formulation & Worked Example
$$\mathbf{b}(\mathbf{S},\boldsymbol{\Omega}) = \sum_{m=1}^{4} g_m(I_1, I_2)\,\mathbf{T}^{(m)}(\mathbf{S},\boldsymbol{\Omega}), \qquad \mathbf{b}\!\left(\mathbf{Q}\mathbf{S}\mathbf{Q}^{\mathsf{T}},\,\mathbf{Q}\boldsymbol{\Omega}\mathbf{Q}^{\mathsf{T}}\right) \equiv \mathbf{Q}\,\mathbf{b}(\mathbf{S},\boldsymbol{\Omega})\,\mathbf{Q}^{\mathsf{T}}$$
where $\mathbf{T}^{(1)} = \mathbf{S}$, $\mathbf{T}^{(2)} = \mathbf{S}\boldsymbol{\Omega} - \boldsymbol{\Omega}\mathbf{S}$, $\mathbf{T}^{(3)} = \mathbf{S}^2 - \frac{1}{3}\mathrm{tr}(\mathbf{S}^2)\mathbf{I}$ denote Pope's symmetric trace-free integrity tensor basis and $I_1 = \mathrm{tr}(\mathbf{S}^2), I_2 = \mathrm{tr}(\boldsymbol{\Omega}^2)$ denote frame-invariant scalars (Pope, 1975; Ling, Kurzawski & Templeton, 2016). Worked example: learned invariant closure captures secondary corner-flow normal-stress anisotropy ($\mathbf{T}^{(2)}, \mathbf{T}^{(3)}$) while satisfying $SO(3)$ frame-rotation equivariance and zero-trace to $< 10^{-15}$!

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
so3_equivariance_err,max_trace_err,test_rel_err
6.295397297775859e-16,1.1102230246251565e-16,0.009170153059898758
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
