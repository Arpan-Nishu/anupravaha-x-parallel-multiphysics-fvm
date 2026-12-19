# Proper Orthogonal Decomposition (POD) & Physics-Regularized Machine Learning CFD Surrogate (`anupravaha-14-pod-ml-cfd-surrogate-framework`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Kolli Saisantosh Rasmik (2025) M.Tech. Thesis under Prof. Amaresh Dalal: Data-Driven Surrogate Models for CFD Problems
- **Topics:** `reduced-order-modeling,pod,machine-learning,cfd-surrogate,scientific-ml,openfoam`

## Mathematical Formulation & Worked Example
$$\mathbf{T}(\boldsymbol{\mu}) \approx \overline{\mathbf{T}} + \sum_{k=1}^{r} a_k(\boldsymbol{\mu})\,\boldsymbol{\phi}_k, \qquad \widehat{\mathbf{a}}(\boldsymbol{\mu}) = \mathbf{K}(\boldsymbol{\mu}, \mathbf{M})\!\left(\mathbf{K}(\mathbf{M}, \mathbf{M}) + \lambda\mathbf{I}\right)^{-1}\mathbf{A}_{\mathrm{train}}$$
where $\mathbf{T}(\boldsymbol{\mu}) \in \mathbb{R}^{N_c}$ denotes full-order Finite Volume temperature field at parameter vector $\boldsymbol{\mu} = (\mathrm{Ra}, \mathrm{Bi})$, $\boldsymbol{\phi}_k$ denotes orthonormal Proper Orthogonal Decomposition (POD) spatial modes from Singular Value Decomposition (SVD), and $\widehat{\mathbf{a}}(\boldsymbol{\mu})$ denotes radial-basis kernel ridge surrogate modal coefficients evaluated in microseconds (Berkooz, Holmes & Lumley, 1993; Rasmik & Dalal, 2025). Worked example: retaining $r = 5$ POD modes captures $>99.9\%$ of parametric thermal-field energy across $40$ CFD snapshots with $>1000\times$ inference speedup.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
pod_modes,captured_energy_pct,test_r2,test_rel_l2,inference_us_per_query
5,100.0,0.9994734267748095,0.005167920888921725,21.913166468342144
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
