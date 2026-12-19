# Short & Concise Email to Prof. Amaresh Dalal (`amaresh@iitg.ac.in`)

**To:** `amaresh@iitg.ac.in` (cc: `amaresh.dalal@gmail.com`)  
**Subject:** Built a 2D/3D C++20 Parallel, AMG/ILU-GMRES & PISO Multiphysics CFD Engine (`AnuPravaha-X` + 100 Live GitHub Solvers)

---

Dear Prof. Dalal,

Seeing your **Current Openings** call for coding and parallelizing an in-house multiphysics Computational Fluid Dynamics (CFD) solver, I built **AnuPravaha-X (`v6.0.0`)** from scratch in zero-dependency **C++20** (with 2D/3D Gmsh `.msh` Computer-Aided Design [CAD] mesh import, Apple Metal / ARM64 NEON Single-Instruction Multiple-Data [SIMD], zero-copy Python C-Application Binary Interface [C-ABI] bindings, and Message Passing Interface [MPI] / PARAM Kamrupa Simple Linux Utility for Resource Management [SLURM] scripts) alongside **100 verified open-source multiphysics, High-Performance Computing (HPC), and Scientific Machine Learning (SciML) solver packages** live at https://github.com/Arpan-Nishu/anupravaha-x-parallel-multiphysics-fvm:

- **2D/3D Parallel, Krylov/AMG, Unsteady PISO & Adjoint Core (`23/23` C++20 Tests):** Mixed 2D Triangle/Quadrilateral and 3D Wedge/Hexahedron grids (Geometric Conservation Law $< 10^{-14}$, Method of Manufactured Solutions $p_{2\mathrm{D}} = 1.97$, $p_{3\mathrm{D}} = 1.94$), zero-fill Incomplete Lower-Upper (`ILU(0)`) Generalized Minimal Residual (`GMRES`, `11.74x` high-Peclet speedup), Galerkin Algebraic Multigrid (`7.63x` Preconditioned Conjugate Gradient speedup), Reverse Cuthill-McKee ordering (`25.9x` bandwidth cut), 2-stage unsteady Pressure-Implicit with Splitting of Operators (`PISO`, `0.068%` Taylor-Green vortex decay error), 2D/3D Rhie-Chow Semi-Implicit Method for Pressure-Linked Equations (`SIMPLE`, *Ghia [1982]* and *Ku [1987]* 3D cavity), vector SIMD (`1,228` Million Cell-Updates Per Second), and unstructured Discrete Adjoint (`3.48e-13` parity with `Dual<double>` automatic differentiation).
- **Lab-Aligned Multiphysics Suite:** Validates monolithic Conjugate Heat Transfer (`3.29e-10` solid-fluid flux closure), *De & Dalal (2006)* square-cylinder convection ($0.12\%$ closure), *Taylor (1966)* Electrohydrodynamics (EHD), *SERB MATRICS* hybrid Phase Change Material (PCM) battery cooling, *TIH* Micro Autonomous Underwater Vehicle (AUV) drag optimization, *2026* Boiler-to-Electrostatic Precipitator (ESP) baffles, *MH2024* metal-hydride beds, Fourier Neural Operators (FNO-2D), Kolmogorov-Arnold Networks (KAN), and Sparse Identification of Nonlinear Dynamics (SINDy).

I have attached the **Technical Dossier (PDF & Word DOCX)**, **12-Slide Executive Deck**, and **A0 Showcase Poster**. Could I meet you briefly for 10 minutes in Mechanical Engineering at your convenience?

Warm regards,  
**Arpan Nishu**  
Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
