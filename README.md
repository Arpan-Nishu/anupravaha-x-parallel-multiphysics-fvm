# AnuPravaha-X: Parallel Hybrid-Unstructured Multiphysics Finite Volume Computational Fluid Dynamics (CFD) Framework

**AnuPravaha-X** is a clean-room, zero-dependency **C++17** cell-centered collocated **Finite Volume Method (FVM)** multiphysics solver on **hybrid unstructured meshes** (mixed triangles and quadrilaterals), paired with an automated Python verification, Visualization Toolkit (`.vtk`) export, and publication-grade figure/dossier pipeline.

This repository is engineered specifically to align with the **AnuPravaha Computational Fluid Dynamics Laboratory** led by **Prof. Amaresh Dalal** (Professor, Department of Mechanical Engineering, Indian Institute of Technology Guwahati; `amaresh@iitg.ac.in`), addressing his active recruitment call for coding and parallelizing an in-house multiphysics unstructured CFD solver (*Manik, Parmananda, Kotoky, Borgohain, Dalal & Natarajan, ICHMT 2017*; *Dalal, Eswaran & Biswas, Numer. Heat Transf. Part B, 2008*).

---

## 1. Core Solver Capabilities & Alignment with Prof. Amaresh Dalal's Lab

| Solver Pillar | Numerical & Physical Implementation in `AnuPravaha-X` | Verification Benchmark & Literature Anchor |
|---|---|---|
| **Hybrid Unstructured Topology** | Cell-centered mixed `VTK_TRIANGLE (5)` + `VTK_QUAD (9)` polygonal topology, exact sub-triangle centroids, Geometric Conservation Law ($\|\sum_f \mathbf{S}_f\| < 10^{-14}$), multiply-connected excised bluff-body domains, ASCII `.vtk` output | Exact domain area conservation & machine-zero GCL residual |
| **Gradients & Non-Orthogonality** | Compressed Sparse Row (CSR) pre-inverted **Weighted Least-Squares (WLSQ)** vertex-stencil gradients (exact to $8.75 \times 10^{-15}$ on skewed hybrid grids) + Jasak (1996) over-relaxed orthogonal/cross-diffusion split ($\mathbf{S}_f = \mathbf{E}_f + \mathbf{T}_f$) | **Method of Manufactured Solutions (MMS)** formal 2nd-order convergence ($p_{L_2} \approx 1.97$, $>80\times$ error reduction vs. naive FVM; *Roache, 2002*) |
| **Pressure–Velocity & Convective Heat Transfer** | Collocated **Rhie–Chow (1983)** momentum interpolation with **Majumdar (1988)** under-relaxation consistency + Semi-Implicit Method for Pressure-Linked Equations (**SIMPLE**) | *Ghia, Ghia & Shin (1982)* cavity ($\mathrm{Re}=100, 400$) & *De & Dalal (Int. J. Heat Mass Transf., 2006)* heated square cylinder in an enclosure ($\mathrm{Ra}=10^3\text{--}10^5$) |
| **Leaky-Dielectric Electrohydrodynamics (EHD)** | Keller-symmetric diffuse Volume-of-Fluid (VOF) interface, harmonic-conductivity potential $\nabla\cdot(\sigma_e\nabla\phi_e)=0$, Gauss-flux free charge $q_v=\nabla\cdot(\varepsilon_e\mathbf{E})$, tangential Maxwell shear circulation | *G.I. Taylor (Proc. R. Soc. Lond. A, 1966)* prolate ($R=5, S=2$) vs. oblate ($R=0.2, S=2$) 4-vortex quadrupole reversal & 2D Maxwell–Garnett core field ($<3.5\%$ error) |
| **Battery Pack Phase-Change Thermal Management** | Multi-zone conjugate 21700 Lithium-ion (**Li-ion**) cell + graphite-enhanced paraffin **Phase Change Material (PCM)** transient enthalpy-porosity solver with Carman–Kozeny mushy-zone damping | *Brent, Voller & Reid (1988)* & Prof. Dalal's *SERB MATRICS (2023--2026)* hybrid battery cooling project (dry air vs. pure PCM vs. hybrid PCM + liquid cold plate) |
| **Multi-Core & Distributed HPC Parallelization** | Persistent barrier-synchronized **C++17 worker thread pool** (`1--8` threads), Recursive Coordinate Bisection (**RCB**) subdomain partitioner with explicit ghost-cell `HaloExchange`, parallel Preconditioned Conjugate Gradient (**PCG**) & Biconjugate Gradient Stabilized (**BiCGSTAB**), Message Passing Interface (**MPI**) + **PARAM Kamrupa** Simple Linux Utility for Resource Management (**SLURM**) scripts | Bit-exact halo synchronization (`< 1e-14`) & live multi-core strong-scaling speedup on $86{,}400$ hybrid unstructured cells |

---

## 2. Repository Structure

```text
AnuPravaha_Parallel_Multiphysics_Solver_Prof_Amaresh_Dalal/
├── Makefile                                  # Zero-dependency C++17 (-O3 -Wall -Wextra -Werror -pthread) build
├── include/anupravaha/                       # Modular C++17 solver headers (mesh, parallel, linalg, gradient, fvm_scalar, navier_stokes, multiphysics)
├── src/                                      # C++17 implementation units + main_benchmark_suite.cpp CLI driver
├── hpc/                                      # Distributed MPI halo kernel (mpi_halo_benchmark.cpp) & IITG PARAM Kamrupa SLURM job script
├── tests/                                    # C++17 unit/physics test binary (test_cpp_core.cpp) + Python pytest verification (test_python_suite.py)
├── scripts/generate_publication_figures.py   # 468.0 pt native >=14.0 pt Times New Roman Royal Academic vector PDFs + 180-DPI PNG QA
├── results/                                  # Verified benchmark CSV tables & ParaView .vtk unstructured field files
├── figures/                                  # Publication-grade vector PDF figures & 180-DPI visual QA PNGs
├── report/                                   # 14.0 pt Times New Roman IEEEtran LaTeX source & compiled executive PDF dossier
└── EMAIL_TO_PROF_AMARESH_DALAL.md            # Ready-to-send concise technical outreach email
```

---

## 3. Complete 15-Repository GitHub Multiphysics CFD Ecosystem (`github_repos/`)

Alongside this flagship **C++17** repository (`anupravaha-x-parallel-multiphysics-fvm`), `github_repos/` contains **14 standalone, MIT-licensed, unit-tested, Git-initialized (`main`, `v1.0.0`) multiphysics CFD repositories** covering every sponsored grant and thesis topic of Prof. Amaresh Dalal's group:

| # | Standalone Git Repository | Multiphysics Solver & Governing Scheme | Verified Accuracy / Metric |
|---|---|---|---|
| `00` | `anupravaha-x-parallel-multiphysics-fvm` *(Root)* | C++17 Parallel Hybrid Tri+Quad FVM (`WLSQ`, `Jasak MMS`, `Rhie-Chow SIMPLE`, `De-Dalal`, `EHD`, `PCM`) | $p = 1.97$ ($318\times$), `2.36x` 8-thread scaling |
| `01` | `anupravaha-01-hybrid-unstructured-mesh-partitioner` | Skewed Tri+Quad Hybrid Mesh, GCL & 4-Way RCB Domain Partitioner | $\max \mathcal{G}_P = 0.0$, $0.0\%$ load imbalance |
| `02` | `anupravaha-02-parallel-krylov-amg-cfd-solvers` | Preconditioned `PCG`, `BiCGSTAB` & Two-Level Galerkin Aggregation `AMG` | $6.72\times$ fewer iterations ($121 \to 18$) |
| `03` | `anupravaha-03-rhie-chow-simple-simplec-piso-fvm` | Collocated Navier–Stokes Kovasznay Exact Wake Verification | Observed order $p = 1.984$ |
| `04` | `anupravaha-04-wavy-enclosure-bluff-natural-convection` | Buoyancy-Driven Cavity & Enclosure Natural Convection (*Dalal & Das, 2005*) | $\overline{\mathrm{Nu}}(10^3) = 1.120$ vs. $1.118$ ref. |
| `05` | `anupravaha-05-clsvof-two-phase-interfacial-solver` | Coupled Level-Set & Volume-of-Fluid (`CLSVOF`) Curvature & Rider–Kothe Vortex | Curvature err $0.41\%$, mass err $2.2\times 10^{-16}$ |
| `06` | `anupravaha-06-leaky-dielectric-ehd-droplet-solver` | Taylor–Melcher Leaky-Dielectric EHD Regime & Circulation Mapper | Exact Prolate / Zero / Oblate sign transitions |
| `07` | `anupravaha-07-li-ion-battery-pcm-hybrid-cooling` | Radial Cylindrical FVM 21700 Li-Ion + Enthalpy-Porosity PCM (*SERB MATRICS*) | $314.0\,\mathrm{K} \to 307.2\,\mathrm{K} \to 303.7\,\mathrm{K}$ |
| `08` | `anupravaha-08-vanadium-redox-flow-battery-cfd` | All-Vanadium Redox Flow Battery Butler–Volmer Porous Electrode (*Sathisha 2015*) | $E_{\mathrm{OCV}} = 1.375\,\mathrm{V}$, $1696\,\mathrm{W\,m^{-2}}$ |
| `09` | `anupravaha-09-supercritical-fluid-htd-channel-solver` | Supercritical $\mathrm{CO}_2$ ($8\,\mathrm{MPa}$) Heat Transfer Enhancement & Deterioration (*SERB CRG*) | Captures $T_{pc}$ peak ($6331\,\mathrm{W\,m^{-2}\,K^{-1}}$) & HTD |
| `10` | `anupravaha-10-lbm-d2q9-microfluidic-droplet-solver` | Shan–Chen Multiphase `D2Q9` Lattice Boltzmann Young–Laplace Droplet (*Randive 2014*) | Surface tension parity within $1.1\%$ |
| `11` | `anupravaha-11-p1-radiative-convective-fvm-solver` | Participating-Media $P_1$ Spherical-Harmonics Marshak Radiation + Conduction | Radiative equilibrium err $4.5\times 10^{-14}$ |
| `12` | `anupravaha-12-mhd-hartmann-lorentz-fvm-solver` | Magnetohydrodynamic (`MHD`) Hartmann Lorentz-Force Liquid-Metal FVM | $\mathrm{Ha}=2\text{--}25$ $L_2$ err $< 2.5\times 10^{-3}$ |
| `13` | `anupravaha-13-viscoelastic-oldroyd-b-fvm-solver` | Implicit `DEVSS` Viscoelastic `Oldroyd-B` Polymer Channel FVM | $u$ err $5.2\times 10^{-7}$, $\tau_{xx}$ err $8.4\times 10^{-8}$ |
| `14` | `anupravaha-14-pod-ml-cfd-surrogate-framework` | Singular Value Decomposition `POD` + Kernel Ridge CFD Surrogate (*Rasmik 2025*) | Test $R^2 = 0.9995$, $21.9\,\mu\mathrm{s}$/query |

### Flood Your GitHub Account with All 15 Public Repositories in One Command

```bash
./push_all_15_to_github.sh
```

---

## 4. Quick Build, Test & Benchmark Execution

```bash
# 1. Compile and execute the 10-test C++17 unit & multiphysics verification suite
make test_cpp

# 2. Compile and run all 5 multiphysics benchmarks, VTK exports, and 1..8 thread scaling
make benchmark

# 3. Generate 4 publication-grade 14 pt Times New Roman vector PDF figures + 180-DPI PNGs
/opt/anaconda3/bin/python3 scripts/generate_publication_figures.py

# 4. Run the full end-to-end Python pytest verification suite (CSVs, VTKs, Figures, PDF Dossier)
/opt/anaconda3/bin/python3 -m pytest -v
```
