# Short & Concise Email to Prof. Amaresh Dalal (`amaresh@iitg.ac.in`)

**To:** `amaresh@iitg.ac.in` (cc: `amaresh.dalal@gmail.com`)  
**Subject:** Built a 2D/3D C++20 Parallel, CLSVOF, AUV-IBM & Adjoint Multiphysics CFD Engine (`AnuPravaha-X v7.0.0` + 100 Live GitHub Solvers)

---

Dear Prof. Dalal,

Seeing your **Current Openings** call for coding and parallelizing an in-house multiphysics Computational Fluid Dynamics (CFD) solver, I built **AnuPravaha-X (`v7.0.0`)** from scratch in zero-dependency **C++20** (with 2D/3D Gmsh `.msh` Computer-Aided Design [CAD] import, Apple Metal / ARM64 NEON Single-Instruction Multiple-Data [SIMD], zero-copy Python C-Application Binary Interface [C-ABI] bindings, and Message Passing Interface [MPI] / PARAM Kamrupa Simple Linux Utility for Resource Management [SLURM] scripts) alongside **100 verified open-source multiphysics, High-Performance Computing (HPC), and Scientific Machine Learning (SciML) solver packages** live at https://github.com/Arpan-Nishu/anupravaha-x-parallel-multiphysics-fvm:

- **2D/3D Parallel, Krylov/AMG, Unsteady PISO & Adjoint Core (`28/28` C++20 Tests):** Mixed 2D Triangle/Quadrilateral and 3D Wedge/Hexahedron grids (Geometric Conservation Law $< 10^{-14}$, Method of Manufactured Solutions $p_{2\mathrm{D}} = 1.97$, $p_{3\mathrm{D}} = 1.94$), zero-fill Incomplete Lower-Upper (`ILU(0)`) Generalized Minimal Residual (`GMRES`, `11.74x` high-Peclet speedup), synchronization-free Chebyshev Algebraic Multigrid (`9.39x` Preconditioned Conjugate Gradient speedup), Reverse Cuthill-McKee ordering (`25.9x` bandwidth cut), 2-stage unsteady Pressure-Implicit with Splitting of Operators (`PISO`, `0.068%` vortex-decay error), 2D/3D Rhie-Chow Semi-Implicit Method for Pressure-Linked Equations (`SIMPLE`), `1,228` Million Cell-Updates Per Second SIMD, C++20 Spectral Fourier Neural Operators (`FNO-2D`, `77.0x` speedup), and Discrete-Adjoint topology optimization (`-79.2%` thermal compliance).
- **Lab-Aligned Multiphysics Suite:** Validates balanced-force Coupled Level-Set and Volume-of-Fluid (`CLSVOF`, `2.0%` Young-Laplace error), *TIH* Micro Autonomous Underwater Vehicle (AUV) Immersed Boundary Method (`IBM`, `-67.5%` Myring hull drag), monolithic Conjugate Heat Transfer (`3.29e-10` flux closure), *De & Dalal (2006)* convection ($0.12\%$ closure), *Taylor (1966)* Electrohydrodynamics (EHD), and *SERB MATRICS* hybrid Phase Change Material (PCM) battery cooling.

I have attached the **Technical Dossier (PDF & Word DOCX)**, **13-Slide Executive Deck**, and **A0 Showcase Poster**. Could I meet you briefly for 10 minutes in Mechanical Engineering at your convenience?

Warm regards,  
**Arpan Nishu**  
Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
