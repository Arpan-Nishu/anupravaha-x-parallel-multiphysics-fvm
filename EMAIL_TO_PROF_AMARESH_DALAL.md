# Short & Concise Email to Prof. Amaresh Dalal (`amaresh@iitg.ac.in`)

**To:** `amaresh@iitg.ac.in` (cc: `amaresh.dalal@gmail.com`)  
**Subject:** Built a 2D/3D C++20 Parallel Multiphysics Computational Fluid Dynamics Engine (`AnuPravaha-X v8.0.0` + 100 Live GitHub Solvers)

---

Dear Prof. Dalal,

Seeing your **Current Openings** call for coding and parallelizing an in-house multiphysics Computational Fluid Dynamics (CFD) solver, I built **AnuPravaha-X (`v8.0.0`)** from scratch in zero-dependency **C++20** alongside **100 verified multiphysics, High-Performance Computing (HPC), and Scientific Machine Learning (SciML) solver packages** (live at https://github.com/Arpan-Nishu/anupravaha-x-parallel-multiphysics-fvm and https://github.com/Arpan-Nishu/anupravaha-x-parallel-multiphysics-fvm/releases/tag/v8.0.0):

- **2D/3D Parallel, Adaptive-Mesh, High-Order & Adjoint Core (`33/33` C++20 Tests):** Mixed 2D/3D Triangle/Quadrilateral/Wedge/Hexahedron grids with Gmsh `.msh` Computer-Aided Design (CAD) import, Kelly Red-Green Adaptive Mesh Refinement (`2.32x` error cut), 3rd-order modal Discontinuous Galerkin (`p = 3.01`, `9,337x` vs. 1st-order Finite Volume Method), Incomplete Lower-Upper Generalized Minimal Residual (`11.74x` speedup), Chebyshev Algebraic Multigrid (`9.39x`), 32/64-bit mixed-precision iterative refinement (`50%` memory saved), `1,228` Million Cell-Updates Per Second hardware vectorization, C++20 Fourier Neural Operators (`77x`), and Discrete-Adjoint fin optimization (`-79.2%` thermal compliance).
- **Lab-Aligned Multiphysics Validation:** Coupled Level-Set and Volume-of-Fluid (`2.0%` Young-Laplace error), Micro Autonomous Underwater Vehicle Immersed Boundary Method (`-67.5%` Myring hull drag), monolithic $P_1$ radiation (`3.27x` Nusselt), Hartmann Magnetohydrodynamics (`0.35%` error), Conjugate Heat Transfer, *De & Dalal (2006)* convection, *Taylor (1966)* Electrohydrodynamics, and hybrid Phase Change Material battery cooling.

I have attached the **Technical Dossier (PDF & Word DOCX)**, **15-Slide Executive Deck**, and **A0 Showcase Poster**. Could I meet you briefly for 10 minutes in Mechanical Engineering at your convenience?

Warm regards,  
**Arpan Nishu**  
Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
