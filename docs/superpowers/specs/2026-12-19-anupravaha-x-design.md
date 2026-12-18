# AnuPravaha-X: Parallel Hybrid-Unstructured Multiphysics Finite Volume CFD Framework — Design Specification

## 1. Intent and Why
Prof. Amaresh Dalal (Professor, Department of Mechanical Engineering, Indian Institute of Technology Guwahati; `amaresh@iitg.ac.in`) actively recruits under his site-wide **Current Openings** notice:
> *"Seeking motivated PhD students/IPDFs with interests in coding and parallelizing an in-house multiphysics CFD solver. Interested candidates may email me."*

His laboratory develops **AnuPravaha** (*Manik, Parmananda, Kotoky, Borgohain, Dalal & Natarajan, ICHMT 2017*; BRNS/DAE hybrid unstructured solver project), a cell-centered collocated **Finite Volume Method (FVM)** framework on hybrid unstructured meshes parallelized across multi-core processors and applied to convective heat transfer (*De & Dalal, Int. J. Heat Mass Transf., 2006*), leaky-dielectric **Electrohydrodynamics (EHD)** (*Taylor, 1966*), and Lithium-ion (**Li-ion**) battery thermal management with **Phase Change Materials (PCMs)** (*SERB MATRICS 2023–2026*).

**AnuPravaha-X** is a clean-room, from-scratch compiled **C++17** parallel hybrid-unstructured multiphysics FVM solver paired with an automated Python verification/visualization pipeline and an executive 14 pt Times New Roman technical dossier designed to demonstrate immediate solver-development and parallelization readiness to Prof. Dalal.

## 2. Goals, Non-Goals, and Anti-Goals
- **Goals:**
  1. Native compiled C++17 cell-centered collocated FVM engine operating on genuine **mixed Triangle + Quadrilateral hybrid unstructured meshes** (including intentionally skewed grids and multiply-connected enclosure-with-square-cylinder topologies), exporting Legacy Visualization Toolkit (`.vtk`) unstructured grids (`VTK_TRIANGLE=5`, `VTK_QUAD=9`) for ParaView.
  2. Persistent zero-spawn-overhead **C++17 barrier-synchronized worker thread pool** (`1, 2, 4, 8` threads) + optional Open Multi-Processing (`#ifdef ANUPRAVAHA_OPENMP`) + **Coordinate/Graph Subdomain Partitioner with explicit Halo/Ghost-Cell Exchange** (`HaloExchange`) + standalone Message Passing Interface (`MPI`) halo kernel and IIT Guwahati **PARAM Kamrupa** Simple Linux Utility for Resource Management (`SLURM`) job script.
  3. Five quantitative verification & benchmark studies:
     - **Study 1 (MMS Verification):** Formal 2nd-order spatial convergence ($p \ge 1.90$) via Method of Manufactured Solutions (MMS) on 4 skewed hybrid Tri+Quad meshes comparing WITH vs. WITHOUT over-relaxed non-orthogonal cross-diffusion correction.
     - **Study 2 (Fluid & Thermal Benchmarks):** Collocated Rhie–Chow + Semi-Implicit Method for Pressure-Linked Equations (`SIMPLE`) validation against *Ghia, Ghia & Shin (1982)* lid-driven cavity ($\mathrm{Re} = 100$) AND *De & Dalal (2006)* Boussinesq natural convection around an inner heated square cylinder inside a cold square enclosure ($\mathrm{Ra} = 10^3, 10^4, 10^5$, $\mathrm{Pr} = 0.71$).
     - **Study 3 (Leaky-Dielectric EHD):** Variable-conductivity harmonic-flux electric potential $\nabla \cdot (\sigma_e \nabla \phi_e) = 0$, Maxwell electric body force $\mathbf{F}_e = q_v \mathbf{E} - \frac{1}{2}|\mathbf{E}|^2 \nabla \varepsilon$, and coupled Taylor quadrupole circulation across prolate ($R > S$) and oblate ($R < S$) regimes validated against *G.I. Taylor (1966)*.
     - **Study 4 (Hybrid Li-Ion Battery + PCM Cooling):** Multi-zone conjugate unstructured transient enthalpy-porosity solver (*Brent, Voller & Reid, 1988*) comparing dry sensible cooling, pure PCM latent clamping, and hybrid PCM + microchannel liquid cooling.
     - **Study 5 (Parallel Strong/Weak Scaling):** Live `1, 2, 4, 8`-thread parallel scaling and partitioned halo-exchange verification on $>100{,}000$ hybrid unstructured cells.
  4. Four publication-grade `468.0 pt` native `>= 14.0 pt` Times New Roman vector PDF figures (Royal Academic Palette, zero `#000000` black) + compiled `IEEEtran` 14 pt Times New Roman technical dossier PDF + ready-to-send email to `amaresh@iitg.ac.in`.
- **Non-Goals:** Commercial GUI wrappers or external black-box CFD dependencies (OpenFOAM/Fluent/FEniCS are not called; every FVM stencil and linear solver is written from scratch in C++17).
- **Anti-Goals:** Fake structured finite-difference arrays disguised as unstructured CFD, unverified equations, sub-14 pt manuscript typography, or pure-black `#000000` ink.

## 3. Approaches Considered
1. **Pure Python / NumPy Solver:** Fast to prototype, but lacks compiled multi-threaded memory-bandwidth scaling and would not impress a C/C++/Fortran HPC solver lab. *(Rejected)*
2. **External MPI-Only C++ Solver Requiring Cluster Installation:** Cannot execute live parallel benchmarks out-of-the-box on macOS without an MPI daemon. *(Rejected)*
3. **Chosen Approach — Self-Contained C++17 Native Thread-Pool + Explicit Subdomain Halo-Exchange Hybrid-Unstructured FVM Engine (`clang++ -std=c++17 -O3 -pthread`) with OpenMP/MPI Hooks & Python Verification/Report Pipeline:** Compiles cleanly in zero external C++ dependencies on any POSIX/Linux/macOS workstation, runs real multi-core hardware threads + explicit subdomain halo buffers locally, includes ready-to-run `mpicxx` + PARAM Kamrupa `SLURM` scripts for cluster deployment, and feeds verified CSV/VTK outputs into ReportLab/PyMuPDF publication figures and LaTeX dossier compilation.
