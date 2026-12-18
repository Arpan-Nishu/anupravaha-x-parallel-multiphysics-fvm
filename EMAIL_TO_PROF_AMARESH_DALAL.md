# Short & Concise Email to Prof. Amaresh Dalal (`amaresh@iitg.ac.in`)

**To:** `amaresh@iitg.ac.in` (cc: `amaresh.dalal@gmail.com`)  
**Subject:** Built a C++20 Parallel & Differentiable Hybrid-Unstructured Multiphysics CFD Suite (`AnuPravaha-X` + 20 Repos) — Research Inquiry

---

Dear Prof. Dalal,

Seeing your **Current Openings** call for coding and parallelizing an in-house multiphysics Computational Fluid Dynamics (CFD) solver, I built **AnuPravaha-X** from scratch in zero-dependency **C++20** (with Message Passing Interface [MPI] and PARAM Kamrupa Simple Linux Utility for Resource Management [SLURM] scripts) plus **20 standalone open-source multiphysics & Scientific Machine Learning (SciML) repositories** aligned with your lab:

- **Parallel & Differentiable Unstructured Core:** Triangle + Quadrilateral grids (`GCL < 1e-14`), Reverse Cuthill–McKee cache bandwidth compression ($22\times$), lock-free atomic barrier scaling, `Dual<double>` automatic-differentiation FVM (`4.2e-10` exact sensitivity), Jasak non-orthogonal Method of Manufactured Solutions ($p = 1.97$, $318\times$ error drop), and Venkatakrishnan-limited `MUSCL-HLL` shock capturing.
- **Validated Multiphysics Suite:** Reproduces *Ghia (1982)* cavity (`RMSE 0.0062`), *De & Dalal (2006)* heated square-cylinder convection ($0.12\%$ flux closure), *Taylor (1966)* Electrohydrodynamics (`EHD`), *SERB MATRICS* hybrid Phase Change Material (`PCM`) battery cooling, `CLSVOF`, `D2Q9` Lattice Boltzmann, $P_1$ radiation, Hartmann `MHD`, `DEVSS` viscoelastic `Oldroyd-B`, Discrete Adjoint, and 2D Fourier Neural Operators (`FNO-2D`).

I have attached the compiled **Technical Dossier PDF** and repository links. Could I meet you briefly for 10 minutes in Mechanical Engineering at your convenience?

Warm regards,  
**Arpan Nishu**  
Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
