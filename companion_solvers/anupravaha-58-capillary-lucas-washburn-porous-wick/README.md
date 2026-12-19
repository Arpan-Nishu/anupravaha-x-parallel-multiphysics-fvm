# Jurin-Lucas-Washburn Porous Heat-Pipe Wick Capillary Imbibition Solver (`anupravaha-58-capillary-lucas-washburn-porous-wick`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Capillary Heat-Pipe & Paper-Microfluidic Porous Meniscus Transport
- **Topics:** `capillary-flow,lucas-washburn,heat-pipe,porous-wick,microfluidics,surface-tension`

## Mathematical Formulation & Worked Example
$$\frac{dh}{dt} = \frac{r_c^2}{8\mu h}\!\left(\frac{2\sigma\cos\theta}{r_c} - \rho g h\right), \qquad h(t\to 0) \approx \sqrt{\frac{r_c\sigma\cos\theta}{2\mu}\,t}, \qquad h_{\mathrm{eq}} = \frac{2\sigma\cos\theta}{\rho g r_c}$$
where $r_c$ denotes effective capillary pore radius, $\sigma$ denotes surface tension, and $h_{\mathrm{eq}}$ denotes Jurin hydrostatic capillary equilibrium height (Lucas, 1918; Washburn, 1921). Worked example: implicit backward-Euler integration reproduces early diffusive $h^2 \propto t$ linearity ($R^2 > 0.9998$) and converges asymptotically to $h_{\mathrm{eq}}$ within $0.1\%$.

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
r2_early_washburn,h_equilibrium_m,h_jurin_exact_m,eq_rel_err
0.9999704498634479,0.1667938060188768,0.16679539297463947,9.514386065223119e-06
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
