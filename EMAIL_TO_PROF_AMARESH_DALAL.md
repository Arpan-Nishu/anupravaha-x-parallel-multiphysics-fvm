# Short & Concise Email to Prof. Amaresh Dalal (`amaresh@iitg.ac.in`)

**To:** `amaresh@iitg.ac.in` (cc: `amaresh.dalal@gmail.com`)  
**Subject:** Built a 2D/3D C++20 Parallel & AMG-Preconditioned Multiphysics CFD Engine (`AnuPravaha-X` + 100 Live GitHub Repos)

---

Dear Prof. Dalal,

Seeing your **Current Openings** call for coding and parallelizing an in-house multiphysics Computational Fluid Dynamics (CFD) solver, I built **AnuPravaha-X (`v5.0.0`)** from scratch in zero-dependency **C++20** (with Apple Metal / ARM64 NEON Single-Instruction Multiple-Data [SIMD], Gmsh `.msh` Computer-Aided Design [CAD] import, zero-copy Python C-Application Binary Interface [C-ABI] bindings, and Message Passing Interface [MPI] / PARAM Kamrupa Simple Linux Utility for Resource Management [SLURM] scripts) alongside **100 verified open-source multiphysics, High-Performance Computing (HPC), and Scientific Machine Learning (SciML) GitHub repositories** (https://github.com/Arpan-Nishu/anupravaha-x-parallel-multiphysics-fvm):

- **2D/3D Parallel, AMG & Differentiable Core (`19/19` C++20 Tests):** Mixed Triangle/Quadrilateral and 3D Wedge/Hexahedron meshes (Geometric Conservation Law $< 10^{-14}$), 2D/3D Rhie–Chow Semi-Implicit Method for Pressure-Linked Equations (SIMPLE) (*Ghia [1982]* and *Ku, Hirsh & Taylor [1987]* 3D cubic cavity), Galerkin Aggregation Algebraic Multigrid (`7.63x` Preconditioned Conjugate Gradient speedup), Reverse Cuthill–McKee ordering (`25.9x` bandwidth cut), vector SIMD (`1,228` Million Cell-Updates Per Second), unstructured Discrete Adjoint (`3.48e-13` parity with `Dual<double>` automatic differentiation), and Jasak Method of Manufactured Solutions ($p_{2\mathrm{D}} = 1.97$, $p_{3\mathrm{D}} = 1.94$).
- **Lab-Aligned Multiphysics Suite:** Validates *De & Dalal (2006)* square-cylinder convection ($0.12\%$ heat closure), *Taylor (1966)* Electrohydrodynamics (EHD), *SERB MATRICS* hybrid Phase Change Material (PCM) battery cooling, *TIH* Micro Autonomous Underwater Vehicle (AUV) drag optimization, *2026* Boiler-to-Electrostatic Precipitator (ESP) baffle design, *MH2024* coupled metal-hydride beds, Fourier Neural Operators (FNO-2D), Kolmogorov–Arnold Networks (KAN), and Sparse Identification of Nonlinear Dynamics (SINDy).

I have attached the **Technical Dossier (PDF & Word DOCX)**, **11-Slide Executive Deck**, and **A0 Showcase Poster**. Could I meet you briefly for 10 minutes in Mechanical Engineering at your convenience?

Warm regards,  
**Arpan Nishu**  
Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
