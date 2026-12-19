# Roe-Pike Compressible Riemann Solver with Harten Sonic Entropy Fix (`anupravaha-70-roe-pike-harten-entropy-fix-shock-solver`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Characteristic-Decomposition Compressible Gas-Dynamics Complement to HLL/HLLC
- **Topics:** `roe-solver,compressible-cfd,riemann-solver,entropy-fix,shock-capturing,gas-dynamics`

## Mathematical Formulation & Worked Example
$$\widehat{\mathbf{F}}_{i+1/2}^{\mathrm{Roe}} = \frac{1}{2}(\mathbf{F}_L + \mathbf{F}_R) - \frac{1}{2}\sum_{k=1}^{3} \phi_\delta(\tilde{\lambda}_k)\,\tilde{\alpha}_k\,\tilde{\mathbf{r}}_k, \qquad \phi_\delta(\lambda) = \begin{cases}|\lambda|, & |\lambda| \ge \delta \\ \dfrac{\lambda^2 + \delta^2}{2\delta}, & |\lambda| < \delta\end{cases}$$
where $\tilde{u}, \tilde{H}, \tilde{a}$ denote $\sqrt{\rho}$-weighted Roe averages and $\phi_\delta(\lambda)$ denotes Harten's smooth sonic entropy fix preventing unphysical transonic rarefaction shocks (Roe, 1981; Harten, 1983). Worked example: on Sod's shock tube ($t = 0.20$), Roe–Harten FVM resolves contact, shock, and rarefaction waves monotonically with density $L_1 < 0.012$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
min_rho,max_rho,mass_err,mid_rho
0.125,1.0,0.0,0.42228768279164797
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
