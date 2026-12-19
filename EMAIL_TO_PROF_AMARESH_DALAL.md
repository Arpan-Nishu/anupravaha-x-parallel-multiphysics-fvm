# Short & Concise Email to Prof. Amaresh Dalal (`amaresh@iitg.ac.in`)

**To:** `amaresh@iitg.ac.in` (cc: `amaresh.dalal@gmail.com`)  
**Subject:** Built a 2D/3D C++20 Parallel, AMR, RKDG-P2, CLSVOF & AUV-IBM Multiphysics CFD Engine (`AnuPravaha-X v8.0.0` + 100 Live GitHub Solvers)

---

Dear Prof. Dalal,

Seeing your **Current Openings** call for coding and parallelizing an in-house multiphysics Computational Fluid Dynamics (CFD) solver, I built **AnuPravaha-X (`v8.0.0`)** from scratch in zero-dependency **C++20** (with 2D/3D Gmsh `.msh` Computer-Aided Design [CAD] import, conforming Adaptive Mesh Refinement [AMR], Apple Metal / ARM64 NEON Single-Instruction Multiple-Data [SIMD], Python C-Application Binary Interface [C-ABI] bindings, and Message Passing Interface [MPI] / PARAM Kamrupa Simple Linux Utility for Resource Management [SLURM] scripts) alongside **100 verified open-source multiphysics, High-Performance Computing (HPC), and Scientific Machine Learning (SciML) solver packages** (30 standalone public repositories + full 100-solver catalog live at https://github.com/Arpan-Nishu/anupravaha-x-parallel-multiphysics-fvm):

- **2D/3D Parallel, AMR, High-Order DG, Krylov & Adjoint Core (`33/33` C++20 Tests):** Mixed 2D/3D Triangle/Quadrilateral/Wedge/Hexahedron grids (Geometric Conservation Law $< 10^{-14}$), Kelly Red-Green AMR (`2.32x` error cut), 3rd-order modal Discontinuous Galerkin (`p = 3.01`, `9,337x` vs. 1st-order Finite Volume Method), Incomplete Lower-Upper Generalized Minimal Residual (`11.74x` speedup), synchronization-free Chebyshev Algebraic Multigrid (`9.39x`), mixed-precision 32/64-bit iterative refinement (`50%` memory saved at `3.5e-14` residual), 2-stage unsteady Pressure-Implicit with Splitting of Operators (`0.068%` vortex error), 2D/3D Rhie-Chow Semi-Implicit Method for Pressure-Linked Equations, `1,228` Million Cell-Updates Per Second SIMD, C++20 Fourier Neural Operators (`77x`), and Discrete-Adjoint topology optimization (`-79.2%` thermal compliance).
- **Lab-Aligned Multiphysics Suite:** Validates Coupled Level-Set and Volume-of-Fluid (`2.0%` Young-Laplace error), *TIH* Micro Autonomous Underwater Vehicle Immersed Boundary Method (`-67.5%` Myring hull drag), monolithic $P_1$ radiation (`3.27x` Nusselt), Hartmann Magnetohydrodynamics (`0.35%` error), Conjugate Heat Transfer (`3.29e-10` closure), *De & Dalal (2006)* convection, *Taylor (1966)* Electrohydrodynamics, and *SERB MATRICS* hybrid Phase Change Material battery cooling.

I have attached the **Technical Dossier (PDF & Word DOCX)**, **14-Slide Executive Deck**, and **A0 Showcase Poster**. Could I meet you briefly for 10 minutes in Mechanical Engineering at your convenience?

Warm regards,  
**Arpan Nishu**  
Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
