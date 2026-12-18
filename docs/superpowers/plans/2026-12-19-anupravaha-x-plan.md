# AnuPravaha-X Parallel Multiphysics CFD Solver Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:executing-plans to implement this plan task-by-task with strict TDD (RED -> Verify RED -> GREEN -> Verify GREEN). Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Build, verify via TDD, benchmark across 1–8 threads, and document `AnuPravaha-X`, an indigenous C++17 parallel cell-centered Finite Volume Method (FVM) multiphysics solver on hybrid unstructured (Triangle + Quadrilateral) grids tailored to Prof. Amaresh Dalal's Current Openings at IIT Guwahati.

**Architecture:** Modular C++17 library (`libanupravaha`) separating hybrid unstructured topology (`mesh`), persistent barrier thread pool + subdomain halo exchange (`parallel`), sparse Krylov linear solvers (`linalg`), Weighted Least-Squares gradients (`gradient`), non-orthogonal FVM convection-diffusion (`fvm_scalar`), collocated Rhie–Chow SIMPLE Navier–Stokes (`navier_stokes`), and coupled EHD + PCM battery multiphysics (`multiphysics`), verified by C++ unit assertions (`tests/test_cpp_core.cpp`) and Python end-to-end physics/typography checks (`tests/test_python_suite.py`).

**Tech Stack:** C++17 (`clang++ -std=c++17 -O3 -pthread`), POSIX threads + OpenMP/MPI hooks, Python 3 (`/opt/anaconda3/bin/python3`: `numpy`, `pytest`, `reportlab`, `fitz`/PyMuPDF), LaTeX (`pdflatex` with `IEEEtran` + `tnr12.sty` strict `>= 14.0 pt` Times New Roman), VTK Legacy Unstructured Grid format.

**Spec:** `docs/superpowers/specs/2026-12-19-anupravaha-x-design.md`

## Global Constraints
- Zero external C++ library dependencies required for local compilation (`clang++ -std=c++17 -O3 -pthread` must compile cleanly with `-Wall -Wextra -Werror`).
- Genuine mixed `VTK_TRIANGLE (5)` + `VTK_QUAD (9)` hybrid unstructured topology with Geometric Conservation Law (GCL) residual `< 1e-13` per cell.
- Partitioned halo-exchange parallel SpMV and WLSQ gradients must match single-thread reference to `< 1e-13`.
- All figures (`468.0 pt` width) and executive dossier PDF must obey `>= 14.0 pt` Times New Roman, Royal Academic Palette (`#1B365D`, `#183153`, `#8A2438`, `#0D7468`, `#B87C18`, zero `#000000` black), All-Borders tables with `Table I:` colon captions, standalone `Figure explanation:` paragraphs, cited self-explanatory formulas, and zero unexplained abbreviations.

## Review Focus
1. **Highly skewed interior vertices on mixed Tri-Quad faces:** Over-relaxed orthogonal vector $\mathbf{E}_f = \frac{\mathbf{S}_f \cdot \mathbf{S}_f}{\mathbf{d}_{PN} \cdot \mathbf{S}_f}\mathbf{d}_{PN}$ must guard against collapsed/inverted elements ($\mathbf{d}_{PN} \cdot \mathbf{S}_f > 0$ verified on every mesh).
2. **Multiply-connected domain with excised inner square cylinder (De & Dalal 2006):** Cell-face topology builder must correctly classify all 4 inner cylinder walls as `BC_INNER_WALL` boundary faces with outward normals pointing from fluid into the solid cylinder.
3. **Pure Neumann pressure-correction Poisson singularity in SIMPLE:** Pin reference cell $p'_0 = 0$ symmetrically in CSR matrix so Parallel Conjugate Gradient (`solve_pcg`) converges deterministically without drift.
4. **Discontinuous electrical conductivity $\sigma_e$ across leaky-dielectric droplet interface:** Face conductivity must use harmonic interpolation $\sigma_f = ((1-\lambda_f)/\sigma_P + \lambda_f/\sigma_N)^{-1}$ so normal current $\mathbf{J}\cdot\mathbf{n}$ is conserved across jumps $R = 5.0$ and $R = 0.2$.
5. **Thread-pool race conditions in face-based flux scatter:** Never scatter face fluxes atomically from threads; either assemble cell-by-cell over precomputed cell-face adjacency lists (`cell.faces`) or accumulate into CSR rows so multi-thread loops are 100% lock-free and bit-reproducible.

---

### Task 1: Hybrid Unstructured Mesh, GCL, Enclosure-Cylinder Topology & VTK Export
**Files:**
- Create: `Makefile`, `include/anupravaha/mesh.hpp`, `src/mesh.cpp`, `tests/test_cpp_core.cpp`
**Interfaces:**
- Produces: `HybridMesh::build_hybrid_box(nx, ny, lx, ly, skew_amp)`, `HybridMesh::build_square_cylinder_enclosure(n_grid, cyl_half_width)`, `HybridMesh::write_vtk(path, scalar_fields, vector_fields)`
- [ ] **Step 1:** Write failing C++ tests in `tests/test_cpp_core.cpp` asserting mixed Tri+Quad counts, total domain area, per-cell GCL `norm(sum(S_f)) < 1e-13`, positive orthogonality `d_PN . S_f > 0`, and inner-cylinder hole area `(1.0 - 0.25*0.25) = 0.9375`.
- [ ] **Step 2:** Run `make test_cpp` to verify RED failure.
- [ ] **Step 3:** Implement `HybridMesh` in `mesh.hpp`/`mesh.cpp` and verify GREEN pass.

### Task 2: Parallel Thread Pool, Subdomain Partitioner + Halo Exchange, CSR Krylov Solvers & WLSQ Gradients
**Files:**
- Create: `include/anupravaha/parallel.hpp`, `src/parallel.cpp`, `include/anupravaha/linalg.hpp`, `src/linalg.cpp`, `include/anupravaha/gradient.hpp`, `src/gradient.cpp`
- Modify: `tests/test_cpp_core.cpp`, `Makefile`
**Interfaces:**
- Produces: `ThreadPool`, `DomainPartition` (`exchange_halos`), `CSRMatrix`, `solve_pcg`, `solve_bicgstab`, `WLSQGradient`
- [ ] **Step 1:** Add failing tests in `tests/test_cpp_core.cpp` for 1-vs-4-thread `ThreadPool::parallel_for`, 4-subdomain `HaloExchange` exactness (`< 1e-14`), parallel `BiCGSTAB` & `PCG` residual `< 1e-10`, and `WLSQGradient` exact reconstruction (`< 1e-12`) of $\phi(x,y) = 1.7 - 2.3x + 4.1y$ on a skewed hybrid Tri-Quad mesh.
- [ ] **Step 2:** Run `make test_cpp` to verify RED failure.
- [ ] **Step 3:** Implement `parallel`, `linalg`, and `gradient` modules and verify GREEN pass.

### Task 3: Non-Orthogonal Hybrid FVM Convection-Diffusion & MMS Order-of-Accuracy Engine
**Files:**
- Create: `include/anupravaha/fvm_scalar.hpp`, `src/fvm_scalar.cpp`
- Modify: `tests/test_cpp_core.cpp`, `Makefile`
**Interfaces:**
- Produces: `solve_convection_diffusion(...)`, `run_mms_convergence_study(...)`
- [ ] **Step 1:** Add failing test asserting MMS observed order of accuracy $p_{L_2} \ge 1.90$ with over-relaxed non-orthogonal cross-diffusion correction enabled on skewed hybrid Tri-Quad grids, and verifying corrected error is strictly lower than uncorrected error.
- [ ] **Step 2:** Run `make test_cpp` to verify RED failure.
- [ ] **Step 3:** Implement `fvm_scalar` and verify GREEN pass.

### Task 4: Collocated Rhie–Chow + SIMPLE Navier–Stokes & De–Dalal (2006) Natural Convection
**Files:**
- Create: `include/anupravaha/navier_stokes.hpp`, `src/navier_stokes.cpp`
- Modify: `tests/test_cpp_core.cpp`, `Makefile`
**Interfaces:**
- Produces: `solve_lid_driven_cavity(...)`, `solve_natural_convection_cylinder(...)`
- [ ] **Step 1:** Add failing tests asserting Ghia et al. (1982) $\mathrm{Re}=100$ centerline velocity $\mathrm{RMSE} < 0.020$ and De & Dalal (2006) cylinder natural convection monotonic Nusselt scaling $\overline{\mathrm{Nu}}(\mathrm{Ra}=10^3) < \overline{\mathrm{Nu}}(\mathrm{Ra}=10^4) < \overline{\mathrm{Nu}}(\mathrm{Ra}=10^5)$ with global heat-flux balance error `< 3%`.
- [ ] **Step 2:** Run `make test_cpp` to verify RED failure.
- [ ] **Step 3:** Implement `navier_stokes` and verify GREEN pass.

### Task 5: Leaky-Dielectric EHD (Taylor 1966) & Hybrid PCM Li-Ion Battery Cooling (Brent et al. 1988)
**Files:**
- Create: `include/anupravaha/multiphysics.hpp`, `src/multiphysics.cpp`, `src/main_benchmark_suite.cpp`, `hpc/mpi_halo_benchmark.cpp`, `hpc/param_kamrupa_slurm.sh`
- Modify: `tests/test_cpp_core.cpp`, `Makefile`
**Interfaces:**
- Produces: `solve_leaky_dielectric_ehd(...)`, `solve_battery_pcm_cooling(...)`, CLI `./bin/anupravaha_benchmark`
- [ ] **Step 1:** Add failing tests asserting EHD interior field agreement with analytical cylinder law, opposite Taylor circulation signs between prolate ($R=5, S=2$) and oblate ($R=0.2, S=2$) droplets, and PCM hybrid battery cooling peak-temperature reduction $\Delta T_{\text{peak}} > 4.0\,\mathrm{K}$ vs. sensible dry cooling.
- [ ] **Step 2:** Run `make test_cpp` to verify RED failure.
- [ ] **Step 3:** Implement `multiphysics` + `main_benchmark_suite.cpp` + HPC scripts and verify GREEN pass.

### Task 6: Python End-to-End Test Suite, 14 pt Vector Figures & Executive Technical Dossier PDF
**Files:**
- Create: `tests/test_python_suite.py`, `scripts/generate_publication_figures.py`, `report/tnr12.sty`, `report/ieeepre.tex`, `report/references.bib`, `report/AnuPravaha_X_Parallel_Multiphysics_Dossier.tex`, `README.md`, `EMAIL_TO_PROF_AMARESH_DALAL.md`
- [ ] **Step 1:** Write `tests/test_python_suite.py` (RED before running benchmark & generating figures/PDF) testing CSV schemas, numerical benchmarks, VTK validity, 4 PDF figures (`468.0 pt` width, `>= 14.0 pt` TNR, zero `#000000`), and compiled dossier PDF (`>= 14.0 pt` TNR, zero `#000000`, Page-2 Abstract).
- [ ] **Step 2:** Run `./bin/anupravaha_benchmark`, `generate_publication_figures.py` (inspecting 180-DPI PNGs visually via `read_file`), compile `AnuPravaha_X_Parallel_Multiphysics_Dossier.pdf`, and run `pytest -v` to confirm 100% GREEN pass.
- [ ] **Step 3:** Initialize Git repository, commit cleanly, and verify `git status` + all deliverables.
