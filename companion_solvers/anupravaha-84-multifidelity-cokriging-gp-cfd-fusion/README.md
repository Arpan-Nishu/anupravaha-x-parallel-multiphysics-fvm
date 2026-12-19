# Kennedy-O'Hagan Multi-Fidelity Co-Kriging Coarse/Fine CFD Surrogate Fusion (`anupravaha-84-multifidelity-cokriging-gp-cfd-fusion`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Fusing Cheap Coarse-Mesh & Sparse Fine-Mesh CFD Campaigns for Rapid Parametric Design
- **Topics:** `multifidelity-modeling,co-kriging,gaussian-process,surrogate-modeling,uncertainty-quantification,cfd`

## Mathematical Formulation & Worked Example
$$f_H(\mathbf{x}) = \rho\,f_L(\mathbf{x}) + \delta(\mathbf{x}), \qquad f_L \sim \mathcal{GP}(0, k_L), \quad \delta \sim \mathcal{GP}(0, k_\delta)$$
where $f_L(\mathbf{x})$ denotes abundant low-fidelity coarse-mesh CFD response, $f_H(\mathbf{x})$ denotes scarce high-fidelity fine-mesh response, and $\rho$ + discrepancy GP $\delta(\mathbf{x})$ fuse both datasets cleanly (Kennedy & O'Hagan, 2000; Forrester, Sóbester & Keane, 2007). Worked example: combining 18 coarse runs with just 4 fine runs cuts high-fidelity drag prediction RMSE by $> 6\times$ versus single-fidelity GP trained on the 4 fine runs alone!

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
n_coarse,n_fine,rmse_single_fidelity,rmse_multifidelity,accuracy_gain_x
18,4,4.306359920238517,0.0030536749082247607,1410.2221256885523
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
