# SINDy / PDE-FIND Sparse Thresholded Least-Squares Nonlinear PDE Discovery (`anupravaha-82-sindy-sparse-regression-pde-discovery`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Data-Driven Governing-Equation Discovery from Flow Snapshots (Brunton, Proctor & Kutz, 2016)
- **Topics:** `sindy,pde-discovery,sparse-regression,burgers-equation,sciml,data-driven-cfd`

## Mathematical Formulation & Worked Example
$$\mathbf{u}_t = \boldsymbol{\Theta}(u, u_x, u_{xx}, u_{xxx})\,\boldsymbol{\xi}, \qquad \boldsymbol{\xi}^{(k+1)} = \mathrm{argmin}_{\mathrm{supp}(\boldsymbol{\xi})\subseteq\mathcal{S}_k}\|\mathbf{u}_t - \boldsymbol{\Theta}\boldsymbol{\xi}\|_2^2, \quad \mathcal{S}_k = \{j : |\xi_j^{(k)}| \ge \lambda_{\mathrm{thr}}\}$$
where $\boldsymbol{\Theta}\in\mathbb{R}^{N_{\mathrm{st}}\times 8}$ denotes candidate nonlinear differential-operator library and Sequential Thresholded Least-Squares (`STLSQ`) prunes spurious terms to uncover the exact parsimonious PDE (Rudy, Brunton, Proctor & Kutz, *Sci. Adv.* 2017). Worked example: from viscous Burgers snapshots ($u_t = -1.0\,u u_x + 0.05\,u_{xx}$), `PDE-FIND` zeros out all 6 extraneous terms (`nnz = 2`) and recovers $(-1.0, +0.05)$ to $< 0.2\%$ error!

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
discovered_nnz,coeff_u_ux,coeff_uxx,adv_abs_err,visc_rel_err
2,-0.9999944584302023,0.0500008717315592,5.5415697977068135e-06,1.7434631183893545e-05
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
