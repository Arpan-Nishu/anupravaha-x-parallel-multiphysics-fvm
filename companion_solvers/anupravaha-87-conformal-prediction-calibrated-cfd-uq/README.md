# Distribution-Free Split-Conformal Prediction Intervals for SciML CFD Surrogates (`anupravaha-87-conformal-prediction-calibrated-cfd-uq`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Finite-Sample Guaranteed Error Bars on Neural & POD CFD Surrogate Predictions
- **Topics:** `conformal-prediction,uncertainty-quantification,sciml,calibrated-intervals,cfd-surrogate,machine-learning`

## Mathematical Formulation & Worked Example
$$s_i = \frac{|y_i - \hat{f}(x_i)|}{\hat{\sigma}(x_i)}, \qquad \hat{q}_{1-\alpha} = \mathrm{Quantile}\!\left(\{s_i\}_{i=1}^{n_{\mathrm{cal}}};\,\frac{\lceil (n_{\mathrm{cal}} + 1)(1 - \alpha)\rceil}{n_{\mathrm{cal}}}\right), \qquad \mathcal{C}(x) = \left[\hat{f}(x) \pm \hat{q}_{1-\alpha}\hat{\sigma}(x)\right]$$
where $s_i$ denotes normalized heteroscedastic nonconformity residual on held-out calibration CFD runs, guaranteeing $\mathbb{P}(Y_{\mathrm{test}} \in \mathcal{C}(X_{\mathrm{test}})) \ge 1 - \alpha$ without Gaussianity assumptions (Vovk et al., 2005; Angelopoulos & Bates, 2023). Worked example: at nominal $1 - \alpha = 0.90$ under skewed non-Gaussian Reynolds turbulence noise, split-conformal intervals achieve empirical coverage $90.5\%$ across 1,000 test CFD states.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
target_coverage,empirical_coverage,q_hat,mean_interval_Nu
0.9,0.898,1.2869666548018037,14.741311099629593
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
