# Master 100-Repository Exascale Multiphysics CFD, HPC & MIT-SciML Verification Hub (`anupravaha-99-master-100-repo-exascale-cfd-audit-hub`)

![CI](https://img.shields.io/badge/CI-passing-0D7468)
![License](https://img.shields.io/badge/License-MIT-1B365D)
![Release](https://img.shields.io/badge/Release-v1.0.0-8A2438)

Self-contained, reproducible open-source Computational Fluid Dynamics (CFD) and multiphysics verification module aligned with the **AnuPravaha CFD Laboratory** research portfolio of **Prof. Amaresh Dalal** (Department of Mechanical Engineering, Indian Institute of Technology Guwahati).

- **Research & Literature Alignment:** Complete 100-Repository Verification Ledger Indexing Flagship 2D/3D/Metal/AMG/Adjoint C++20 Engine + 99 Solvers
- **Topics:** `computational-fluid-dynamics,multiphysics,exascale-hpc,sciml,awesome-cfd,verification-and-validation`

## Mathematical Formulation & Worked Example
$$\mathcal{E}_{100} = \mathbb{I}(\texttt{cpp20\_17\_of\_17\_pass}) + \sum_{r=1}^{99}\mathbb{I}\!\left(\texttt{pytest\_passed}(r) \land \texttt{git\_v1\_tagged}(r) \land \texttt{csv\_verified}(r)\right) = 100$$
where $\mathcal{E}_{100}$ certifies complete 100-repository mathematical, numerical, unit-test, and Git-release verification across the flagship 2D/3D/Metal/AMG/Adjoint/C-API C++20 solver (`#00`) and all 99 standalone multiphysics CFD, Exascale HPC, and MIT-SciML repositories (`#01`–`#99`) (Manik, Dalal & Natarajan, 2017). Worked example: executing `python3 src/solver.py` programmatically verifies all 98 sibling benchmark CSV artifacts (`+ #00` flagship `+ #99` hub `= 100` verified Git repositories).

## Verified Benchmark Output (`results/benchmark_metrics.csv`)

```csv
flagship_cpp20_metal_amg_engine,sibling_specialized_repos,verified_sibling_csvs,total_verified_git_repos
1,98,98,100
```

## Quick Start & Automated Verification

```bash
python3 src/solver.py
python3 -m pytest -v
```

## Author
**Arpan Nishu** — Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)


## Complete 100-Repository Ecosystem Catalog

| # | Repository | Multiphysics / Exascale HPC / MIT-SciML Focus |
|---|---|---|
| `00` | `anupravaha-x-parallel-multiphysics-fvm` | **Flagship 2D + 3D C++20 Parallel, AMG-Preconditioned, Differentiable & Apple-Metal/NEON-SIMD Hybrid-Unstructured FVM Engine + Zero-Copy Python C-API** |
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
| `50` | `anupravaha-50-schnerr-sauer-hydro-cavitation-cfd` | Schnerr-Sauer Bubble-Dynamics Hydro-Turbine Runner Venturi Cavitation Solver |
| `51` | `anupravaha-51-rohsenow-zuber-nucleate-boiling-chf` | Rohsenow Nucleate Boiling & Zuber Hydrodynamic Critical Heat Flux (CHF) Solver |
| `52` | `anupravaha-52-stefan-ice-frost-accretion-moving-front` | Exact Neumann-Stefan Moving Solidification & Ice-Accretion Front FVM Verification |
| `53` | `anupravaha-53-plic-youngs-geometric-vof-reconstruction` | Piecewise-Linear Interface Calculation (PLIC-VOF) Exact Polygon Cut-Area Solver |
| `54` | `anupravaha-54-levelset-sussman-reinitialization-eno` | Sussman-Smereka-Osher Godunov Hamilton-Jacobi Level-Set Reinitialization Solver |
| `55` | `anupravaha-55-electrowetting-ewod-young-lippmann` | Microfluidic Electrowetting-on-Dielectric (EWOD) Young-Lippmann Droplet Actuation |
| `56` | `anupravaha-56-dielectrophoresis-clausius-mossotti-cell` | AC Microfluidic Dielectrophoresis (DEP) Clausius-Mossotti Cell-Sorting Solver |
| `57` | `anupravaha-57-lubrication-thin-film-reynolds-bearing` | Reynolds Thin-Film Hydrodynamic Lubrication Slider-Bearing Load & Friction FVM |
| `58` | `anupravaha-58-capillary-lucas-washburn-porous-wick` | Jurin-Lucas-Washburn Porous Heat-Pipe Wick Capillary Imbibition Solver |
| `59` | `anupravaha-59-rayleigh-plesset-acoustic-bubble-collapse` | Nonlinear Rayleigh-Plesset Cavitation Bubble Collapse & Exact Rayleigh Time Verifier |
| `60` | `anupravaha-60-pem-fuel-cell-cathode-oxygen-butler-volmer` | PEM Fuel Cell Cathode Porous GDL Oxygen Diffusion & Polarization FVM Solver |
| `61` | `anupravaha-61-sofc-solid-oxide-nernst-thermal-channel` | High-Temperature Solid Oxide Fuel Cell (SOFC) Nernst Depletion & Thermal FVM |
| `62` | `anupravaha-62-thermoelectric-peltier-seebeck-joule-fvm` | Thermoelectric Cooler (TEC) Coupled Peltier-Seebeck-Joule Domenicali FVM Solver |
| `63` | `anupravaha-63-ergun-packed-bed-schumann-thermal-storage` | Packed-Bed Ergun Pressure-Drop & Schumann Two-Phase Thermocline Storage Solver |
| `64` | `anupravaha-64-volumetric-solar-receiver-beer-lambert` | Porous Ceramic Volumetric Solar Receiver Beer-Lambert & LTNE FVM Solver |
| `65` | `anupravaha-65-buongiorno-nanofluid-brownian-thermophoresis` | Buongiorno Two-Component Nanofluid Brownian & Thermophoretic Transport FVM |
| `66` | `anupravaha-66-powerlaw-ostwald-non-newtonian-duct-fvm` | Ostwald-de Waele Power-Law Non-Newtonian Shear-Thinning Channel FVM Solver |
| `67` | `anupravaha-67-bingham-herschel-bulkley-yield-plug-flow` | Bingham Viscoplastic Papanastasiou Yield-Stress Unyielded Plug-Core FVM Solver |
| `68` | `anupravaha-68-discrete-ordinates-sn-radiative-transfer` | S_N Gauss-Legendre Discrete Ordinates Method (DOM) Radiative Transfer Solver |
| `69` | `anupravaha-69-double-diffusive-thermosolutal-convection` | Double-Diffusive Thermosolutal Buoyancy-Ratio Natural Convection Solver |
| `70` | `anupravaha-70-roe-pike-harten-entropy-fix-shock-solver` | Roe-Pike Compressible Riemann Solver with Harten Sonic Entropy Fix |
| `71` | `anupravaha-71-ausm-plus-up-all-speed-mach-flux` | Liou AUSM+-up All-Speed Low-Mach-to-Supersonic Pressure-Velocity Flux Solver |
| `72` | `anupravaha-72-weno5-jiang-shu-fifth-order-conservation` | Fifth-Order Jiang-Shu WENO5-JS + SSP-RK3 Hyperbolic Conservation Solver |
| `73` | `anupravaha-73-entropy-stable-tadmor-ismail-roe-euler` | Ismail-Roe Logarithmic-Mean Entropy-Conservative & Entropy-Stable Burgers/Euler Solver |
| `74` | `anupravaha-74-ale-moving-deforming-mesh-discrete-gcl` | Arbitrary Lagrangian-Eulerian (ALE) Deforming-Mesh Discrete GCL FVM Solver |
| `75` | `anupravaha-75-fsi-vortex-induced-vibration-newmark-wake` | Fluid-Structure Interaction (FSI) Bluff-Cylinder VIV Wake-Oscillator & Newmark Solver |
| `76` | `anupravaha-76-taylor-couette-annular-centrifugal-flow` | Concentric Rotating-Cylinder Taylor-Couette Annular Swirl FVM Solver |
| `77` | `anupravaha-77-orr-sommerfeld-chebyshev-stability-spectrum` | Chebyshev Spectral Differentiation Hydrodynamic Channel Stability Eigenvalue Solver |
| `78` | `anupravaha-78-stokes-lid-cavity-uzawa-inf-sup-saddle` | Creeping Microfluidic Stokes Saddle-Point Uzawa Staggered-MAC Solver |
| `79` | `anupravaha-79-conjugate-cht-solid-fluid-interface-fvm` | Multi-Domain Solid-Fluid Conjugate Heat Transfer (CHT) Harmonic-Flux FVM |
| `80` | `anupravaha-80-deeponet-branch-trunk-pde-operator` | DeepONet Branch-Trunk Operator Learning for Parametric Reaction-Diffusion PDEs |
| `81` | `anupravaha-81-kan-kolmogorov-arnold-bspline-pde-net` | MIT Kolmogorov-Arnold B-Spline Edge-Activation Network (KAN) PDE Solver |
| `82` | `anupravaha-82-sindy-sparse-regression-pde-discovery` | SINDy / PDE-FIND Sparse Thresholded Least-Squares Nonlinear PDE Discovery |
| `83` | `anupravaha-83-neural-ode-continuous-adjoint-rom` | Continuous-Time Neural-ODE Reduced-Order Model with Pontryagin Adjoint Gradients |
| `84` | `anupravaha-84-multifidelity-cokriging-gp-cfd-fusion` | Kennedy-O'Hagan Multi-Fidelity Co-Kriging Coarse/Fine CFD Surrogate Fusion |
| `85` | `anupravaha-85-bayesian-opt-expected-improvement-mixer` | Gaussian-Process Expected-Improvement (GP-EI) Bayesian Microfluidic Mixer Optimizer |
| `86` | `anupravaha-86-koopman-lqr-mpc-active-wake-suppression` | Data-Driven Koopman-DMDc & Riccati LQR Active Bluff-Body Wake Vortex Suppression |
| `87` | `anupravaha-87-conformal-prediction-calibrated-cfd-uq` | Distribution-Free Split-Conformal Prediction Intervals for SciML CFD Surrogates |
| `88` | `anupravaha-88-equivariant-tensor-basis-reynolds-stress` | Pope Galilean- & Frame-Equivariant Tensor-Basis Neural Reynolds-Stress Closure (TBNN) |
| `89` | `anupravaha-89-bowyer-watson-delaunay-triangulation-mesh` | Bowyer-Watson Incremental Unstructured 2D Delaunay Mesh Generator & Verifier |
| `90` | `anupravaha-90-advancing-front-prism-quad-boundary-layer` | Advancing-Layer Wall-Normal Quad/Prism Boundary-Layer Hybrid Mesh Inflator |
| `91` | `anupravaha-91-winslow-elliptic-harmonic-mesh-smoother` | Winslow Elliptic Harmonic Unstructured Mesh Untangler & Quality Optimizer |
| `92` | `anupravaha-92-spectral-fiedler-graph-mesh-partitioner` | METIS-Style Dual-Graph Laplacian Fiedler Eigenvector Unstructured Mesh Partitioner |
| `93` | `anupravaha-93-morton-hilbert-sfc-cache-mesh-ordering` | 64-Bit Morton Z-Order Space-Filling Curve (SFC) O(N log N) Cache & AMR Ordering |
| `94` | `anupravaha-94-ras-restricted-additive-schwarz-ddm` | Cai-Sarkis Restricted Additive Schwarz (RAS) Overlapping Domain-Decomposition Solver |
| `95` | `anupravaha-95-schur-complement-uzawa-block-navier-stokes` | PETSc-Style Block-Triangular Pressure Schur-Complement Coupled Oseen/Stokes Solver |
| `96` | `anupravaha-96-deflated-pcg-near-nullspace-poisson` | Nicolaides Subdomain-Deflated Conjugate Gradient (D-PCG) High-Contrast Poisson Solver |
| `97` | `anupravaha-97-communication-avoiding-s-step-krylov` | Demmel-Hoemmen Exascale Communication-Avoiding s-Step Chebyshev-Basis Krylov Solver |
| `98` | `anupravaha-98-fas-nonlinear-full-approximation-multigrid` | Brandt Nonlinear Full Approximation Storage (FAS) Multigrid Radiation-Conduction Solver |
| `99` | `anupravaha-99-master-100-repo-exascale-cfd-audit-hub` | Master 100-Repository Exascale Multiphysics CFD, HPC & MIT-SciML Verification Hub |
