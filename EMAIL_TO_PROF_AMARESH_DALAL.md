# Short & Concise Email to Prof. Amaresh Dalal (`amaresh@iitg.ac.in`)

**To:** `amaresh@iitg.ac.in` (cc: `amaresh.dalal@gmail.com`)  
**Subject:** Built a C++17 Parallel Hybrid-Unstructured Multiphysics FVM Solver (`AnuPravaha-X`) — PhD/Research Inquiry

---

Dear Prof. Dalal,

Seeing your **Current Openings** call for coding and parallelizing an in-house multiphysics Computational Fluid Dynamics (CFD) solver, I built **AnuPravaha-X** from scratch in zero-dependency **C++17** (with Message Passing Interface [MPI] and PARAM Kamrupa Simple Linux Utility for Resource Management [SLURM] scripts) alongside **14 companion open-source multiphysics CFD repositories** aligned with your lab:

- **Hybrid Unstructured FVM Core:** Triangle + Quadrilateral grids (`max GCL < 1e-14`), pre-inverted Weighted Least-Squares gradients (`8.75e-15` linear error), Jasak non-orthogonal Method of Manufactured Solutions ($p = 1.97$, $318\times$ error drop), and Majumdar-consistent Rhie–Chow Semi-Implicit Method for Pressure-Linked Equations (`SIMPLE`).
- **Validated Multiphysics & Parallel Scaling:** Reproduces *Ghia (1982)* cavity (`RMSE < 0.008`), *De & Dalal (2006)* heated square-cylinder convection ($0.07\%$ flux closure), *Taylor (1966)* Electrohydrodynamics (`EHD`), *Brent et al. (1988)* hybrid Phase Change Material (`PCM`) battery cooling, and multi-core strong scaling + ghost-cell halo exchange.

I have attached the compiled **Technical Dossier PDF** and code links. Could I meet you briefly for 10 minutes in Mechanical Engineering at your convenience?

Warm regards,  
**Arpan Nishu**  
Indian Institute of Technology Guwahati (`n.arpan@iitg.ac.in`)
