# Gaussian-Process Expected-Improvement (GP-EI) Bayesian Microfluidic Mixer Optimizer (`anupravaha-85-bayesian-opt-expected-improvement-mixer`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Sample-Efficient Active Design of Microfluidic & Heat-Transfer Geometries
- **Topics:** `bayesian-optimization,expected-improvement,gaussian-process,microfluidic-mixer,design-optimization,sciml`

## Mathematical Formulation & Worked Example
$$\mathrm{EI}(\mathbf{x}) = (\mu(\mathbf{x}) - f^+) \Phi(Z) + \sigma(\mathbf{x})\phi(Z), \qquad Z = \frac{\mu(\mathbf{x}) - f^+}{\sigma(\mathbf{x})}$$
where $(\mu(\mathbf{x}), \sigma^2(\mathbf{x}))$ denote Gaussian-Process posterior mean and variance over expensive CFD design space, $f^+$ denotes best observed mixing index, and $\Phi, \phi$ denote standard normal CDF and PDF balancing exploration and exploitation (Jones, Schonlau & Welch, 1998). Worked example: in 10 sequential CFD evaluations over a multimodal 2D serpentine-baffle response surface, GP-EI reaches $> 99\%$ of the true global optimum.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
init_best,final_best,true_global_opt,optimality_ratio
0.6142770302497162,0.8536516747508638,0.85731221087918,0.9957302181377281
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
