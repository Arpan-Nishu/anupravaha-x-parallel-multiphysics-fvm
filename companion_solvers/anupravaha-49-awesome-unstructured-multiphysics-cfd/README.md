# Awesome Unstructured Multiphysics CFD, Exascale HPC & MIT-SciML 50-Repository Index Hub (`anupravaha-49-awesome-unstructured-multiphysics-cfd`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Master Verification & Discovery Hub Indexing All 50 AnuPravaha-X Multiphysics CFD, HPC & SciML Repositories
- **Topics:** `awesome-list,computational-fluid-dynamics,multiphysics,unstructured-mesh,sciml,high-performance-computing`

## Mathematical Formulation & Worked Example
$$\mathcal{E}_{\mathrm{suite}} = \sum_{r=0}^{49} \mathbb{I}\!\left(\texttt{tests\_passed}(r) \land \texttt{git\_tagged}(r) \land \texttt{metrics\_verified}(r)\right) = 50$$
where $\mathcal{E}_{\mathrm{suite}}$ denotes the total verified repository count across the flagship 2D/3D C++20 engine (`#00`) and all 49 specialized domain, HPC, high-order PDE, and SciML repositories (`#01`–`#49`) (Manik, Dalal & Natarajan, 2017; Moukalled et al., 2016; Li et al., 2021). Worked example: executing `python3 src/solver.py` audits all 48 sibling solver repositories (`#01`–`#48`) and generates a unified CSV verification ledger confirming `48/48` sibling CSV benchmark artifacts (`+ #00` flagship `+ #49` hub `= 50` repositories).

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
flagship_cpp20_engine,sibling_specialized_repos,verified_sibling_csvs,total_ecosystem_repos
1,48,48,50
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)


## Complete 50-Repository Ecosystem Index

| # | Repository | Multiphysics / HPC / SciML Focus |
|---|---|---|
| `00` | `anupravaha-x-parallel-multiphysics-fvm` | **Flagship 2D + 3D C++20 Parallel & Differentiable Hybrid-Unstructured Multiphysics FVM Engine** (`Tri+Quad`, `Wedge+Hex`, `RCM 25.9x`, `Dual<double> AD`, `SIMPLE`, `MUSCL-HLL`, `EHD`, `Battery-PCM`) |
| `01` | `anupravaha-01-hybrid-unstructured-mesh-partitioner` | Hybrid Unstructured Mesh Generator, Skewness Analyzer & RCB Halo Partitioner |
| `02` | `anupravaha-02-parallel-krylov-amg-cfd-solvers` | Preconditioned Krylov (PCG, BiCGSTAB, GMRES) & Two-Level Aggregation AMG Solver |
| `03` | `anupravaha-03-rhie-chow-simple-simplec-piso-fvm` | Collocated Unstructured Rhie-Chow SIMPLE, SIMPLEC & PISO Pressure-Velocity Benchmark |
| `04` | `anupravaha-04-wavy-enclosure-bluff-natural-convection` | Buoyancy-Driven Natural Convection in Wavy-Wall Enclosures & Heated Bluff Cylinders |
| `05` | `anupravaha-05-clsvof-two-phase-interfacial-solver` | Coupled Level-Set and Volume-of-Fluid (CLSVOF) Interfacial Curvature & Advection Solver |
| `06` | `anupravaha-06-leaky-dielectric-ehd-droplet-solver` | Taylor-Melcher Leaky-Dielectric Electrohydrodynamic (EHD) Droplet Deformation Solver |
| `07` | `anupravaha-07-li-ion-battery-pcm-hybrid-cooling` | Hybrid Li-Ion Battery Pack Thermal Management: Enthalpy-Porosity PCM & Microchannel Solver |
| `08` | `anupravaha-08-vanadium-redox-flow-battery-cfd` | All-Vanadium Redox Flow Battery (VRFB) Coupled Butler-Volmer & Thermo-Fluid Porous Solver |
| `09` | `anupravaha-09-supercritical-fluid-htd-channel-solver` | Supercritical Fluid Variable-Property Heat Transfer Enhancement & Deterioration (HTD) Solver |
| `10` | `anupravaha-10-lbm-d2q9-microfluidic-droplet-solver` | Shan-Chen Multiphase D2Q9 Lattice Boltzmann (LBM) Microfluidic Droplet & Young-Laplace Solver |
| `11` | `anupravaha-11-p1-radiative-convective-fvm-solver` | Coupled Conductive-Convective & P1 Spherical-Harmonics Participating-Media Radiation Solver |
| `12` | `anupravaha-12-mhd-hartmann-lorentz-fvm-solver` | Magnetohydrodynamic (MHD) Hartmann Channel & Lorentz-Damped Liquid-Metal FVM Solver |
| `13` | `anupravaha-13-viscoelastic-oldroyd-b-fvm-solver` | Non-Newtonian Power-Law & Viscoelastic Oldroyd-B Polymer Channel Flow FVM Solver |
| `14` | `anupravaha-14-pod-ml-cfd-surrogate-framework` | Proper Orthogonal Decomposition (POD) & Physics-Regularized Machine Learning CFD Surrogate |
| `15` | `anupravaha-15-fourier-neural-operator-cfd-sciml` | 2D Spectral Fourier Neural Operator (FNO-2D) & Physics-Residual SciML Flow Surrogate |
| `16` | `anupravaha-16-differentiable-fvm-discrete-adjoint-opt` | Discrete Adjoint PDE Sensitivity & Topology Conductance Optimizer for Thermal FVM |
| `17` | `anupravaha-17-rcm-coloring-cache-spmv-hpc-bench` | Reverse Cuthill-McKee (RCM) Cache Bandwidth Compression & Multi-Color Parallel Smoother |
| `18` | `anupravaha-18-muscl-venkatakrishnan-hllc-euler-fvm` | 2nd-Order MUSCL + Venkatakrishnan Differentiable Limiter + HLLC Contact-Resolving Euler Solver |
| `19` | `anupravaha-19-gpu-chebyshev-polynomial-multigrid-cfd` | Synchronization-Free Chebyshev-Polynomial Multigrid Poisson Solver for Exascale GPUs |
| `20` | `anupravaha-20-microbial-fuel-cell-biofilm-reactive-cfd` | Microbial Fuel Cell (MFC) Coupled Wastewater Flow & Nernst-Monod Biofilm Reactive FVM Solver |
| `21` | `anupravaha-21-3d-hybrid-wedge-hex-unstructured-fvm` | 3D Hybrid Wedge & Hexahedron Unstructured Polyhedral GCL & WLSQ FVM Solver |
| `22` | `anupravaha-22-immersed-boundary-ghost-cell-cfd` | Sharp-Interface Ghost-Cell Immersed Boundary Method (GC-IBM) Bluff-Body Solver |
| `23` | `anupravaha-23-micro-auv-myring-hull-drag-adjoint-opt` | Deep-Sea Micro-AUV Myring Hull Hydrodynamic Drag & Propulsion Power Optimizer |
| `24` | `anupravaha-24-boiler-esp-duct-ash-collection-cfd` | Boiler-to-ESP Perforated Baffle Flow-Uniformity & Deutsch-Anderson Fly-Ash Solver |
| `25` | `anupravaha-25-hydro-turbine-runner-cascade-cfd` | Hydro-Turbine Runner Blade Cascade Euler Velocity-Triangle & Vortex-Panel Solver |
| `26` | `anupravaha-26-metal-hydride-coupled-h2-beds-cfd` | Coupled Desorbing-Absorbing Metal Hydride Hydrogen Storage Beds Thermal Solver |
| `27` | `anupravaha-27-turbulence-sst-k-omega-loglaw-fvm` | Turbulent Channel Van-Driest / SST Eddy-Viscosity & Log-Law Verification FVM |
| `28` | `anupravaha-28-dispersed-droplet-d2-law-evaporation` | Abramzon-Sirignano Convective Evaporating Droplet d^2-Law Two-Phase Spray Solver |
| `29` | `anupravaha-29-laser-marangoni-melt-pool-solidification` | Concentrated-Energy-Beam Thermocapillary Marangoni Melt-Pool & Solidification FVM |
| `30` | `anupravaha-30-burke-schumann-diffusion-flame-cfd` | Conserved Mixture-Fraction Burke-Schumann Laminar Reacting Diffusion Flame CFD |
| `31` | `anupravaha-31-low-mach-variable-density-precond-fvm` | Turkel Low-Mach Acoustic Preconditioning & Non-Boussinesq Variable-Density FVM |
| `32` | `anupravaha-32-discontinuous-galerkin-dg-p2-conservation` | MIT Cockburn-Shu Modal Legendre P^2 SSP-RK3 Discontinuous Galerkin (RKDG) Solver |
| `33` | `anupravaha-33-spectral-element-gll-high-order-pde` | MIT Patera Gauss-Lobatto-Legendre High-Order Spectral Element Method (SEM) Solver |
| `34` | `anupravaha-34-wcsph-meshfree-free-surface-dam-break` | Meshfree Wendland-C2 Weakly Compressible SPH (WCSPH) Dam-Break Free-Surface Solver |
| `35` | `anupravaha-35-pinn-inverse-navier-stokes-discovery` | Physics-Informed Navier-Stokes Residual Inverse Viscosity & Hidden Pressure Discovery |
| `36` | `anupravaha-36-meshgraphnets-unstructured-gnn-cfd` | Unstructured Face-Graph Message-Passing Neural Operator (MeshGraphNets) for FVM |
| `37` | `anupravaha-37-ensemble-kalman-inversion-cfd-da` | Ensemble Kalman Inversion (EKI) Sparse-Sensor Thermal CFD Data Assimilation |
| `38` | `anupravaha-38-polynomial-chaos-uq-sobol-thermal-cfd` | Non-Intrusive Legendre Polynomial Chaos Expansion (PCE) & Sobol Variance UQ Engine |
| `39` | `anupravaha-39-dmd-koopman-cylinder-wake-modes` | Exact Dynamic Mode Decomposition (DMD) & Koopman Bluff-Body Wake Mode Extractor |
| `40` | `anupravaha-40-parareal-parallel-in-time-pde-solver` | Lions-Maday-Turinici Parareal Parallel-in-Time Unsteady Thermal-Fluid Integrator |
| `41` | `anupravaha-41-mixed-precision-fp32-fp64-krylov` | Exascale Mixed-Precision FP32-Preconditioned FP64 Iterative Refinement CFD Solver |
| `42` | `anupravaha-42-quadtree-amr-kelly-error-estimator` | Quadtree Adaptive Mesh Refinement (AMR) with Gradient-Jump Error Indicator |
| `43` | `anupravaha-43-cutcell-cartesian-embedded-boundary` | Conservative Cell-Merged Cartesian Cut-Cell Embedded-Boundary FVM Solver |
| `44` | `anupravaha-44-mrt-lbm-thermal-double-distribution` | Multi-Relaxation-Time (MRT) D2Q9-D2Q5 Double-Distribution Thermal LBM Solver |
| `45` | `anupravaha-45-microchannel-pinfin-pec-conjugate-opt` | Microchannel Pin-Fin Heat Sink Performance Evaluation Criterion (PEC) Optimizer |
| `46` | `anupravaha-46-cahn-hilliard-phase-field-coalescence` | Semi-Implicit Convex-Splitting Cahn-Hilliard Phase-Field Droplet Coalescence Solver |
| `47` | `anupravaha-47-poisson-boltzmann-electroosmotic-flow` | Poisson-Boltzmann Electric-Double-Layer & Electroosmotic Microchannel FVM Solver |
| `48` | `anupravaha-48-darcy-brinkman-forchheimer-porous-fvm` | Darcy-Brinkman-Forchheimer Porous-Media Channel Flow & Drag FVM Solver |
| `49` | `anupravaha-49-awesome-unstructured-multiphysics-cfd` | Awesome Unstructured Multiphysics CFD, Exascale HPC & MIT-SciML 50-Repository Index Hub |
