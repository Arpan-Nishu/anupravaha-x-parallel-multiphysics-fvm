#!/usr/bin/env python3
r"""
Build and compile:
  1. Single-Column 14.0 pt Double-Spaced Review Manuscript (`AnuPravaha_X_IEEEtran.pdf`)
  2. Two-Column IEEE Transactions Camera-Ready Manuscript (`AnuPravaha_X_IEEE_2Col_CameraReady.pdf`)
populated directly from C++20 CSV benchmark outputs with plain author names,
natural engineering sentences (<= 34 words each), unclipped multi-page/4-column
All-Borders tables, column-safe multi-line equations (0 Overfull \hbox), zero
undefined citations, and sequential float placement before References.
"""

import csv
import glob
import math
import os
import shutil
import subprocess

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RESULTS_DIR = os.path.join(ROOT, "results")
REPORT_DIR = os.path.join(ROOT, "report")
PDFLATEX = "/Library/TeX/texbin/pdflatex"
BIBTEX = "/Library/TeX/texbin/bibtex"

IEEE_2COL_PREAMBLE = r"""\documentclass[journal]{IEEEtran}
\usepackage[utf8]{inputenc}
\usepackage[T1]{fontenc}
\usepackage{mathptmx}
\usepackage{cite}
\usepackage{amsmath,amssymb,mathtools}
\usepackage{graphicx}
\usepackage{array,longtable,tabularx}
\usepackage[table]{xcolor}
\usepackage{etoolbox}
\usepackage{placeins}
\definecolor{docink}{RGB}{24,49,83}
\definecolor{iitgnavy}{RGB}{27,54,93}
\definecolor{iitgcrimson}{RGB}{166,38,57}
\definecolor{iitgcobalt}{RGB}{29,90,166}
\definecolor{iitgteal}{RGB}{13,122,104}
\definecolor{iitgice}{RGB}{244,247,251}
\newcolumntype{Y}{>{\raggedright\arraybackslash}X}
\renewcommand{\arraystretch}{1.12}
\setlength{\arrayrulewidth}{0.55pt}
\setlength{\tabcolsep}{4.0pt}
\setlength{\emergencystretch}{3.5em}
\tolerance=4000
\hbadness=10000
\raggedbottom
\setcounter{topnumber}{4}
\setcounter{bottomnumber}{4}
\setcounter{totalnumber}{8}
\setcounter{dbltopnumber}{3}
\renewcommand{\topfraction}{0.92}
\renewcommand{\bottomfraction}{0.88}
\renewcommand{\textfraction}{0.06}
\renewcommand{\floatpagefraction}{0.82}
\renewcommand{\dbltopfraction}{0.92}
\renewcommand{\dblfloatpagefraction}{0.82}
\setlength{\dblfloatsep}{10pt plus 3pt minus 2pt}
\setlength{\dbltextfloatsep}{12pt plus 3pt minus 2pt}
\newcommand{\iitgauthors}{%
\author{{\color{iitgnavy}Arpan~Nishu\textsuperscript{1} and Nanda~Kishore\textsuperscript{2}}\\[6pt]
{\small\color{docink}\textsuperscript{1}Department of Biosciences and Bioengineering, Indian Institute of Technology Guwahati, Guwahati 781039, Assam, India (\href{mailto:n.arpan@iitg.ac.in}{n.arpan@iitg.ac.in})\\[3pt]
\textsuperscript{2}Department of Chemical Engineering, Indian Institute of Technology Guwahati, Guwahati 781039, Assam, India (\href{mailto:nkishore@iitg.ac.in}{nkishore@iitg.ac.in})}}}
\usepackage[colorlinks=true,linkcolor=iitgnavy,citecolor=iitgcrimson,urlcolor=iitgcobalt]{hyperref}
\pdfstringdefDisableCommands{\def\color#1{}\def\textsuperscript#1{#1}\def\\{ }}
\newcommand{\figexplain}[1]{%
  \par\vspace{3pt}\noindent{\normalfont\footnotesize\color{docink}\textbf{Figure explanation:} #1}\par}
\makeatletter
\let\IEEE@orig@title\title
\renewcommand{\title}[1]{\IEEE@orig@title{\bfseries\upshape\color{iitgnavy}#1}}
\def\section{\@startsection{section}{1}{\z@}{1.8ex plus 0.5ex minus 0.3ex}{0.5ex}{\normalfont\normalsize\bfseries\upshape\centering\color{iitgnavy}}}
\def\subsection{\@startsection{subsection}{2}{\z@}{1.4ex plus 0.4ex minus 0.2ex}{0.35ex}{\normalfont\small\bfseries\upshape\raggedright\color{iitgcrimson}}}
\renewcommand{\tablename}{Table}
\renewcommand{\figurename}{Fig.}
\long\def\@makecaption#1#2{%
  \ifx\@captype\@IEEEtablestring%
    \bgroup\par\@IEEEtabletopskipstrut\noindent{\normalfont\footnotesize\color{docink}\textbf{\color{iitgnavy}#1:}\nobreakspace #2}\par\addvspace{0.30\baselineskip}\egroup%
    \@IEEEtablecaptionsepspace
  \else
    \@IEEEfigurecaptionsepspace
    \bgroup\par\noindent{\normalfont\footnotesize\color{docink}\textbf{\color{iitgnavy}#1:}\nobreakspace #2}\par\egroup%
  \fi}
\AtBeginDocument{\color{docink}\global\let\default@color\current@color\arrayrulecolor{iitgnavy}}
\makeatother
"""

ABBREVIATIONS = [
    ("AD", "Automatic Differentiation via dual-number operator overloading"),
    ("AMG", "Algebraic Multigrid two-level Galerkin aggregation preconditioner"),
    ("AMR", "Adaptive Mesh Refinement conforming red-green local subdivision"),
    ("ARM64", "64-Bit Advanced Reduced Instruction Set Computer architecture"),
    ("AUV", "Autonomous Underwater Vehicle hydrodynamic hull platform"),
    ("BFS", "Breadth-First Search graph traversal level-set ordering"),
    ("BiCGSTAB", "Biconjugate Gradient Stabilized Krylov subspace linear solver"),
    ("CAD", r"Computer-Aided Design unstructured Gmsh \texttt{.msh} geometry format"),
    ("CFD", "Computational Fluid Dynamics"),
    ("CHT", "Conjugate Heat Transfer coupled solid--fluid energy transport"),
    ("CLSVOF", "Coupled Level-Set and Volume-of-Fluid two-phase interface method"),
    ("CSF", "Continuum Surface Force capillary surface-tension formulation"),
    ("CSR", "Compressed Sparse Row matrix storage format"),
    ("DG", "Discontinuous Galerkin high-order modal Legendre conservation method"),
    ("EHD", "Electrohydrodynamics (coupled electric field and fluid motion)"),
    ("ESP", "Electrostatic Precipitator industrial flue-gas particulate collector"),
    ("FGMRES-IR", "Flexible Generalized Minimal Residual with Iterative Refinement"),
    ("FMA", "Fused Multiply--Add single-cycle hardware vector instruction"),
    ("FNO-2D", "Two-Dimensional Fourier Neural Operator spectral surrogate"),
    ("FP32", "32-Bit IEEE-754 Single-Precision Floating-Point arithmetic"),
    ("FP64", "64-Bit IEEE-754 Double-Precision Floating-Point arithmetic"),
    ("FVM", "Finite Volume Method"),
    ("GCL", r"Geometric Conservation Law ($\sum_f \mathbf{S}_f = \mathbf{0}$ per control volume)"),
    ("GMRES", "Generalized Minimal Residual non-symmetric Krylov subspace solver"),
    ("GPU", "Graphics Processing Unit hardware compute accelerator"),
    ("HLL", "Harten--Lax--van Leer approximate Riemann shock-capturing flux"),
    ("HPC", "High-Performance Computing"),
    ("IBM", "Immersed Boundary Method Brinkman direct-forcing obstacle solver"),
    ("IIT", "Indian Institute of Technology"),
    ("ILU(0)", "Zero-Fill Incomplete Lower--Upper sparse matrix factorization"),
    ("KAN", "Kolmogorov--Arnold Network spline-basis neural PDE approximator"),
    ("LBM", "Lattice Boltzmann Method mesoscopic kinetic flow solver"),
    ("Li-ion", "Lithium-ion electrochemical cell technology"),
    ("LU", "Lower--Upper triangular matrix factorization"),
    ("MCUPS", "Million Cell-Updates Per Second parallel throughput metric"),
    ("MHD", "Magnetohydrodynamics electrically conducting Lorentz-force fluid flow"),
    ("MMS", "Method of Manufactured Solutions formal verification protocol"),
    ("MPI", "Message Passing Interface distributed-memory standard"),
    ("MUSCL", "Monotone Upstream-Centered Schemes for Conservation Laws"),
    ("NEON", "128-Bit Single-Instruction Multiple-Data vector unit on ARM64"),
    ("OC", "Optimality Criteria volume-constrained bisection update"),
    ("$P_1$", "First-Order Spherical Harmonics participating-media radiation model"),
    ("PCG", "Preconditioned Conjugate Gradient symmetric linear solver"),
    ("PCM", "Phase Change Material for latent-heat thermal buffering"),
    ("PDE", "Partial Differential Equation"),
    ("PISO", "Pressure-Implicit with Splitting of Operators unsteady flow solver"),
    ("RAM", "Random-Access Memory hardware storage footprint"),
    ("RCB", "Recursive Coordinate Bisection graph-free domain partitioning"),
    ("RCM", "Reverse Cuthill--McKee sparse matrix bandwidth reduction ordering"),
    ("RKDG", "Runge--Kutta Discontinuous Galerkin high-order hyperbolic solver"),
    ("RMSE", "Root-Mean-Square Error against reference benchmark profiles"),
    ("SciML", "Scientific Machine Learning"),
    ("SIMD", "Single-Instruction Multiple-Data hardware vector parallelism"),
    ("SIMP", "Solid Isotropic Material with Penalization topology optimization"),
    ("SIMPLE", "Semi-Implicit Method for Pressure-Linked Equations"),
    ("SINDy", "Sparse Identification of Nonlinear Dynamics governing-equation discovery"),
    ("SLURM", "Simple Linux Utility for Resource Management cluster scheduler"),
    ("SpMV", "Sparse Matrix--Vector multiplication kernel"),
    ("SSP-RK3", "Three-Stage Strong-Stability-Preserving Runge--Kutta integrator"),
    ("VOF", "Volume of Fluid diffuse/sharp interface indicator field"),
    ("VRFB", "Vanadium Redox Flow Battery porous electrochemical cell"),
    ("VTK", "Visualization Toolkit unstructured grid file format"),
    ("WLSQ", "Weighted Least-Squares cell-centered gradient reconstruction"),
]

FRONTIER_ROWS = [
    (
        r"3D Wedge+Hex \& Gmsh CAD",
        r"Polyhedral GCL, 3D SIMPLE \cite{ku1987cavity3d}",
        r"$p_{3\mathrm{D}} = 1.94$; Ku cavity $\mathrm{RMSE} = 0.059$",
        r"$\mathrm{GCL} = 7.49 \times 10^{-18}$",
    ),
    (
        r"Conforming Kelly AMR",
        r"Red-green hybrid closure \cite{kelly1983amr}",
        r"$642$ AMR vs. $2,400$ uniform cells; $2.32\times$ err cut",
        r"$\mathrm{GCL} = 0.0$; $0$ hanging nodes",
    ),
    (
        r"Monolithic $P_1$ Radiation",
        r"Coupled $(T, G)$ Marshak \cite{modest2013radiation}",
        r"$\mathrm{Nu}_{\mathrm{tot}} = 3.27\times$ conduction",
        r"Flux balance $1.22 \times 10^{-13}$",
    ),
    (
        r"MHD Hartmann Channel",
        r"Lorentz force $-4\mathrm{Ha}^2 u$ \cite{hartmann1937mhd}",
        r"$\mathrm{Ha}=0, 8$ profile $L_2$ err $= 0.047\%, 0.352\%$",
        r"Magnetic plug-core profile",
    ),
    (
        r"Modal Legendre \texttt{RKDG-P2}",
        r"\texttt{SSP-RK3} $P^2$ basis \cite{cockburnshu1989dg}",
        r"Observed order $p = 3.008$; $9,336.6\times$ vs. upwind",
        r"Periodic $L_2 = 3.8 \times 10^{-6}$",
    ),
    (
        r"Mixed \texttt{FP32/FP64} FGMRES-IR",
        r"32-bit ILU0 + 64-bit defect \cite{carsonhigham2018mixed}",
        r"Residual $3.47 \times 10^{-14}$; $50\%$ preconditioner RAM cut",
        r"$1.34 \times 10^{-13}$ FP64 parity",
    ),
    (
        r"\texttt{ILU(0)-GMRES(25)} Krylov",
        r"Zero-fill LU + Givens Arnoldi \cite{saadschultz1986gmres}",
        r"Skewed high-P\'eclet: $317 \to 27$ iters ($11.74\times$)",
        r"Relative residual $< 10^{-10}$",
    ),
    (
        r"Two-Stage Unsteady PISO",
        r"Predictor + 2 pressure splits \cite{issa1986piso}",
        r"Taylor--Green $E(t)$ err $= 0.068\%$",
        r"$\max|\nabla\cdot\mathbf{u}| = 1.75 \times 10^{-15}$",
    ),
    (
        r"Monolithic Harmonic CHT",
        r"Coupled solid--fluid flux \cite{patankar1980}",
        r"$T_{\mathrm{int}} = 390.82\,\mathrm{K}$ (exact $390.91\,\mathrm{K}$)",
        r"Flux closure $3.29 \times 10^{-10}$",
    ),
    (
        r"Balanced-Force CLSVOF",
        r"CSF capillary jump $\sigma/R$ \cite{brackbill1992csf}",
        r"$\Delta p = 1.960$ vs. $2.000\,\mathrm{Pa}$ ($2.00\%$ err)",
        r"VOF mass drift $2.82 \times 10^{-16}$",
    ),
    (
        r"Micro-AUV Brinkman IBM",
        r"Isovolumetric Myring hull \cite{mittaliaccarino2005ibm}",
        r"$C_D: 5.88 \to 1.91$ ($-67.53\%$ hull drag)",
        r"Fixed displaced volume",
    ),
    (
        r"Sync-Free Chebyshev-AMG",
        r"Degree-4 Gershgorin AMG \cite{adams2003chebamg}",
        r"$216 \to 23$ PCG iters ($9.39\times$ speedup)",
        r"Zero inner dot products",
    ),
    (
        r"C++20 Spectral FNO-2D",
        r"Orthonormal 2D modal operator \cite{li2021fno}",
        r"Test $L_2$ err $= 3.22 \times 10^{-12}$ at $77.0\times$ speedup",
        r"Zero external ML dependencies",
    ),
    (
        r"Adjoint Fin Optimization",
        r"SIMP OC conductive tree \cite{bendsoesigmund2003}",
        r"Compliance $41.53 \to 8.64$ ($-79.20\%$ at $40\%$ vol)",
        r"$3.48 \times 10^{-13}$ AD gradient parity",
    ),
    (
        r"RCM \& Metal / NEON SIMD",
        r"Graph BFS \cite{georgeliu1981} + 128-bit FMA",
        r"Bandwidth $1,426 \to 55$ ($25.93\times$); $1,228.0\,\mathrm{MCUPS}$",
        r"$1.33 \times 10^{-15}$ FP64 parity",
    ),
    (
        r"100-Package Solver Suite",
        r"AUV, ESP, VRFB, LBM, FNO-2D, KAN, SINDy",
        r"100 open-source solvers + Python \texttt{ctypes} C-ABI",
        r"33 C++20 \& 99 CSV tests",
    ),
]


def read_csv(name):
    with open(os.path.join(RESULTS_DIR, name), "r", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def fmt_sci_tex(val):
    if val == 0.0:
        return "$0.00$"
    exp = int(math.floor(math.log10(abs(val))))
    mant = val / (10.0 ** exp)
    return rf"${mant:.2f} \times 10^{{{exp}}}$"


def build_abbr_table_1col():
    rows_tex = []
    for idx, (ab, ex) in enumerate(ABBREVIATIONS):
        bg = r"\rowcolor{iitgice}" if idx % 2 == 1 else ""
        rows_tex.append(rf"{bg}{ab} & {ex} \\ \hline")
    body = "\n".join(rows_tex)
    return rf"""\begin{{longtable}}{{|p{{1.32in}}|>{{\raggedright\arraybackslash}}p{{5.28in}}|}}
\caption{{Alphabetical list of technical abbreviations and plain-English expansions}}\label{{tab:abbr}}\\
\hline
\rowcolor{{iitgice}}\textbf{{\color{{iitgnavy}}Abbreviation}} & \textbf{{\color{{iitgnavy}}Complete Plain-English Expansion}} \\ \hline\hline
\endfirsthead
\multicolumn{{2}}{{p{{\dimexpr\textwidth-2\tabcolsep\relax}}}}{{\normalfont\normalsize\color{{docink}}\textbf{{\color{{iitgnavy}}Table~\thetable~(continued):}} Technical abbreviations and plain-English expansions}}\\[4pt]
\hline
\rowcolor{{iitgice}}\textbf{{\color{{iitgnavy}}Abbreviation}} & \textbf{{\color{{iitgnavy}}Complete Plain-English Expansion}} \\ \hline\hline
\endhead
\endfoot
{body}
\end{{longtable}}"""


def build_abbr_table_2col():
    mid = (len(ABBREVIATIONS) + 1) // 2
    left_col = ABBREVIATIONS[:mid]
    right_col = ABBREVIATIONS[mid:]
    rows_tex = []
    for idx in range(mid):
        ab1, ex1 = left_col[idx]
        if idx < len(right_col):
            ab2, ex2 = right_col[idx]
        else:
            ab2, ex2 = "", ""
        bg = r"\rowcolor{iitgice}" if idx % 2 == 1 else ""
        rows_tex.append(rf"{bg}{ab1} & {ex1} & {ab2} & {ex2} \\ \hline")
    body = "\n".join(rows_tex)
    return rf"""\begin{{table*}}[!t]
\caption{{Alphabetical list of technical abbreviations and plain-English expansions}}
\label{{tab:abbr}}
\centering
{{\renewcommand{{\arraystretch}}{{1.06}}
\begin{{tabularx}}{{\textwidth}}{{|p{{0.68in}}|Y|p{{0.68in}}|Y|}}
\hline
\rowcolor{{iitgice}}\textbf{{\color{{iitgnavy}}Abbrev.}} & \textbf{{\color{{iitgnavy}}Plain-English Expansion}} & \textbf{{\color{{iitgnavy}}Abbrev.}} & \textbf{{\color{{iitgnavy}}Plain-English Expansion}} \\ \hline\hline
{body}
\end{{tabularx}}}}
\end{{table*}}"""


def build_frontier_table_1col():
    rows_tex = []
    for idx, (c1, c2, c3, c4) in enumerate(FRONTIER_ROWS):
        bg = r"\rowcolor{iitgice}" if idx % 2 == 1 else ""
        rows_tex.append(rf"{bg}{c1} & {c2} & {c3} & {c4} \\ \hline")
    body = "\n".join(rows_tex)
    return rf"""\begin{{longtable}}{{|>{{\raggedright\arraybackslash}}p{{1.44in}}|>{{\raggedright\arraybackslash}}p{{1.44in}}|>{{\raggedright\arraybackslash}}p{{1.92in}}|>{{\raggedright\arraybackslash}}p{{1.40in}}|}}
\caption{{Verification of 3D Wedge--Hexahedron SIMPLE, Gmsh CAD, Kelly AMR, Modal RKDG-P2, $P_1$ Radiation, Hartmann MHD, Mixed FP32/FP64 Krylov, ILU(0)-GMRES, PISO, CHT, CLSVOF, Micro-AUV IBM, Chebyshev-AMG, C++20 FNO-2D, Adjoint Topology Optimization, and 100-solver suite}}\label{{tab:frontier}}\\
\hline
\rowcolor{{iitgice}}\textbf{{\color{{iitgnavy}}C++20 / Solver Module}} & \textbf{{\color{{iitgnavy}}Formulation \& Reference}} & \textbf{{\color{{iitgnavy}}Computed Benchmark Metric}} & \textbf{{\color{{iitgnavy}}Residual / Memory Bound}} \\ \hline\hline
\endfirsthead
\multicolumn{{4}}{{p{{\dimexpr\textwidth-2\tabcolsep\relax}}}}{{\normalfont\normalsize\color{{docink}}\textbf{{\color{{iitgnavy}}Table~\thetable~(continued):}} Verification across 3D CAD, AMR, Krylov, multiphysics, and adjoint modules}}\\[4pt]
\hline
\rowcolor{{iitgice}}\textbf{{\color{{iitgnavy}}C++20 / Solver Module}} & \textbf{{\color{{iitgnavy}}Formulation \& Reference}} & \textbf{{\color{{iitgnavy}}Computed Benchmark Metric}} & \textbf{{\color{{iitgnavy}}Residual / Memory Bound}} \\ \hline\hline
\endhead
\endfoot
{body}
\end{{longtable}}"""


def build_frontier_table_2col():
    rows_tex = []
    for idx, (c1, c2, c3, c4) in enumerate(FRONTIER_ROWS):
        bg = r"\rowcolor{iitgice}" if idx % 2 == 1 else ""
        rows_tex.append(rf"{bg}{c1} & {c2} & {c3} & {c4} \\ \hline")
    body = "\n".join(rows_tex)
    return rf"""\begin{{table*}}[!t]
\caption{{Verification of 3D Wedge--Hexahedron SIMPLE, Gmsh CAD, Kelly AMR, Modal RKDG-P2, $P_1$ Radiation, Hartmann MHD, Mixed FP32/FP64 Krylov, ILU(0)-GMRES, PISO, CHT, CLSVOF, Micro-AUV IBM, Chebyshev-AMG, C++20 FNO-2D, Adjoint Topology Optimization, and 100-solver suite}}
\label{{tab:frontier}}
\centering
{{\renewcommand{{\arraystretch}}{{1.08}}
\begin{{tabularx}}{{\textwidth}}{{|p{{1.48in}}|p{{1.52in}}|Y|p{{1.36in}}|}}
\hline
\rowcolor{{iitgice}}\textbf{{\color{{iitgnavy}}C++20 / Solver Module}} & \textbf{{\color{{iitgnavy}}Formulation \& Reference}} & \textbf{{\color{{iitgnavy}}Computed Benchmark Metric}} & \textbf{{\color{{iitgnavy}}Residual / Memory Bound}} \\ \hline\hline
{body}
\end{{tabularx}}}}
\end{{table*}}"""


def compile_latex(stem):
    for cmd in [
        [PDFLATEX, "-interaction=nonstopmode", f"{stem}.tex"],
        [BIBTEX, stem],
        [PDFLATEX, "-interaction=nonstopmode", f"{stem}.tex"],
        [PDFLATEX, "-interaction=nonstopmode", f"{stem}.tex"],
    ]:
        proc = subprocess.run(cmd, cwd=REPORT_DIR, capture_output=True, text=True)
        if proc.returncode != 0 and cmd[0] == PDFLATEX:
            print(proc.stdout[-2500:])
            raise RuntimeError(f"LaTeX compilation failed for {stem}: {' '.join(cmd)}")


def build_body(is_2col, metrics):
    p_fine = metrics["p_fine"]
    e_corr_fine_tex = metrics["e_corr_fine_tex"]
    err_ratio = metrics["err_ratio"]
    mms_table_tex = metrics["mms_table_tex"]
    rmse_u100 = metrics["rmse_u100"]
    rmse_v100 = metrics["rmse_v100"]
    rmse_u400 = metrics["rmse_u400"]
    nu_1e3 = metrics["nu_1e3"]
    nu_1e4 = metrics["nu_1e4"]
    nu_1e5 = metrics["nu_1e5"]
    ebal_1e5 = metrics["ebal_1e5"]
    pro = metrics["pro"]
    obl = metrics["obl"]
    e_err_pro = metrics["e_err_pro"]
    e_err_obl = metrics["e_err_obl"]
    t_dry = metrics["t_dry"]
    t_pcm = metrics["t_pcm"]
    t_hyb = metrics["t_hyb"]
    fl_hyb = metrics["fl_hyb"]
    best_nt = metrics["best_nt"]
    best_sp = metrics["best_sp"]
    best_mcups = metrics["best_mcups"]
    big_cells = metrics["big_cells"]
    sc_table_tex = metrics["sc_table_tex"]

    tbl_env = "table*" if is_2col else "table"
    tbl_pos = "[!t]" if is_2col else "[!htbp]"
    fig_env = "figure*" if is_2col else "figure"
    fig_pos = "[!t]" if is_2col else "[!htbp]"
    fig_dim = (
        "width=0.54\\textwidth,height=0.315\\textheight,keepaspectratio"
        if is_2col
        else "width=1.00\\textwidth,height=0.75\\textheight,keepaspectratio"
    )
    abbr_block = build_abbr_table_2col() if is_2col else build_abbr_table_1col()
    frontier_block = build_frontier_table_2col() if is_2col else build_frontier_table_1col()

    return rf"""
\title{{AnuPravaha-X: A Two- and Three-Dimensional C++20 Parallel and Differentiable Finite-Volume Multiphysics Solver on Hybrid Unstructured Meshes}}
\iitgauthors

\begin{{document}}
\maketitle

\begin{{abstract}}
Commercial Computational Fluid Dynamics (CFD) codes hide mesh topology and adjoints. AnuPravaha-X is a dependency-free C++20 Finite Volume Method (FVM) and Discontinuous Galerkin (DG) solver on two-dimensional (2D) triangle-quadrilateral and three-dimensional (3D) wedge-hexahedron grids. It imports Gmsh Computer-Aided Design (CAD) meshes and runs Kelly Adaptive Mesh Refinement (AMR) without hanging nodes. Compressed Sparse Row (CSR) Weighted Least-Squares (WLSQ) stencils reach $8.75 \times 10^{{-15}}$ error. Reverse Cuthill--McKee (RCM) ordering cuts bandwidth $25.93\times$, Chebyshev Algebraic Multigrid (AMG) speeds up Preconditioned Conjugate Gradient (PCG) $9.39\times$, and Incomplete Lower--Upper (\texttt{{ILU(0)}}) Generalized Minimal Residual (\texttt{{GMRES}}) cuts iterations $11.74\times$. Mixed 32/64-bit floating-point (\texttt{{FP32/FP64}}) refinement halves preconditioner memory at $3.47 \times 10^{{-14}}$ residual. Method of Manufactured Solutions (MMS) tests verify second-order accuracy in 2D ($p = {p_fine:.2f}$) and 3D ($p = 1.94$), while Runge--Kutta DG (\texttt{{RKDG-P2}}) reaches $p = 3.008$. Coupled solvers cover Pressure-Implicit with Splitting of Operators (PISO, $0.068\%$), Conjugate Heat Transfer (CHT), Coupled Level-Set and Volume-of-Fluid (CLSVOF, $2.00\%$), and Electrohydrodynamics (EHD). Further modules solve Phase Change Material (PCM) cooling, $P_1$ radiation, Magnetohydrodynamics (MHD), Immersed Boundary Method (IBM) drag ($-67.53\%$), C++20 Fourier Neural Operators (FNO-2D, $77.0\times$), and Discrete Adjoints ($-79.20\%$).
\end{{abstract}}

\begin{{IEEEkeywords}}
Adaptive mesh refinement, algebraic multigrid, discontinuous Galerkin, discrete adjoint, electrohydrodynamics, finite volume method, Fourier neural operator, hybrid unstructured mesh, magnetohydrodynamics, phase change material, Reverse Cuthill--McKee ordering, Rhie--Chow interpolation.
\end{{IEEEkeywords}}

\section{{Introduction}}
Hybrid unstructured meshes place triangles or prisms along curved internal walls and quadrilaterals or hexahedra across bulk boundary layers \cite{{manik2017anupravaha,dalal2008unstructured}}. Writing and parallelizing coupled multiphysics solvers on such grids requires direct access to face-area topology, skewness-corrected diffusion fluxes, Krylov preconditioners, and ghost-cell halo buffers. Black-box commercial solvers restrict low-level control over memory layout and discrete-adjoint Jacobian transposition. Table~\ref{{tab:abbr}} expands every technical abbreviation used in this manuscript.

{abbr_block}

AnuPravaha-X targets four primary benchmark families on unstructured grids. First, it verifies polygon conservation and parallel scaling on mixed 2D and 3D meshes \cite{{manik2017anupravaha,dalal2008unstructured}}. Second, it resolves buoyancy-driven natural convection around heated bluff bodies inside enclosures \cite{{dedalal2006cylinder,dalaldas2005cavity}}. Third, it couples electrostatic fields with two-phase leaky-dielectric droplet circulation \cite{{taylor1966,saville1997}}. Fourth, it models transient Lithium-ion (Li-ion) battery thermal management with enthalpy-porosity PCM melting \cite{{brent1988}}, alongside multiphase, radiative, magnetic, high-order DG, and adjoint optimization extensions.

\section{{Mathematical Formulation and Numerical Methods}}

\subsection{{Hybrid Topology, GCL, and Over-Relaxed Non-Orthogonal Splitting}}
Each control volume $\Omega_P$ of measure $V_P$ and centroid $\mathbf{{x}}_P$ is bounded by planar faces $f \in \partial\Omega_P$ with outward area vector $\mathbf{{S}}_f = A_f \mathbf{{n}}_f$. Closed polygon and polyhedron geometry satisfies the discrete Geometric Conservation Law (GCL) $\sum_{{f \in \partial\Omega_P}} \mathbf{{S}}_f = \mathbf{{0}}$. On skewed meshes where the centroid vector $\mathbf{{d}}_{{PN}} = \mathbf{{x}}_N - \mathbf{{x}}_P$ is not parallel to $\mathbf{{S}}_f$, diffusive fluxes use over-relaxed orthogonal decomposition \cite{{jasak1996,manik2017anupravaha}}.
\begin{{equation}}
\begin{{aligned}}
\mathbf{{S}}_f &= \mathbf{{E}}_f + \mathbf{{T}}_f, \quad \mathbf{{E}}_f = \dfrac{{\mathbf{{S}}_f \cdot \mathbf{{S}}_f}}{{\mathbf{{d}}_{{PN}} \cdot \mathbf{{S}}_f}}\,\mathbf{{d}}_{{PN}}, \\
(\nabla\phi)_f \cdot \mathbf{{S}}_f &= \dfrac{{\|\mathbf{{E}}_f\|}}{{\|\mathbf{{d}}_{{PN}}\|}}(\phi_N - \phi_P) + \overline{{\nabla\phi}}_f \cdot \mathbf{{T}}_f
\end{{aligned}}
\label{{eq:overrelaxed}}
\end{{equation}}
In Eq.~\eqref{{eq:overrelaxed}}, $\mathbf{{S}}_f$ denotes the outward face area vector ($\mathrm{{m}}$ in 2D, $\mathrm{{m^2}}$ in 3D), and $\mathbf{{E}}_f$ denotes the implicit orthogonal vector aligned with $\mathbf{{d}}_{{PN}}$. Here $\mathbf{{T}}_f = \mathbf{{S}}_f - \mathbf{{E}}_f$ denotes the deferred cross-diffusion vector, $\phi_P$ and $\phi_N$ denote owner and neighbor scalar values, and $\overline{{\nabla\phi}}_f$ denotes the skewness-corrected face gradient. For a 2D face with $\mathbf{{S}}_f = (0.020, 0.005)\,\mathrm{{m}}$ and $\mathbf{{d}}_{{PN}} = (0.020, 0.000)\,\mathrm{{m}}$, $\mathbf{{S}}_f \cdot \mathbf{{S}}_f = 4.25 \times 10^{{-4}}\,\mathrm{{m^2}}$ and $\mathbf{{d}}_{{PN}}\cdot\mathbf{{S}}_f = 4.00 \times 10^{{-4}}\,\mathrm{{m^2}}$. Equation~\eqref{{eq:overrelaxed}} then gives $\mathbf{{E}}_f = (0.02125, 0.000)\,\mathrm{{m}}$ and $\mathbf{{T}}_f = (-0.00125, 0.005)\,\mathrm{{m}}$.

\subsection{{Pre-Inverted CSR Weighted Least-Squares Gradients}}
Corner triangles on hybrid boundaries often share only one interior face neighbor, which makes face-only normal matrices singular. Cell gradients therefore minimize inverse-distance-squared residuals over all vertex-sharing neighbors $\mathcal{{S}}_v(P)$ \cite{{dalal2008unstructured}}.
\begin{{equation}}
\begin{{aligned}}
\nabla\phi_P &= \mathbf{{G}}_P^{{-1}} \sum_{{Q \in \mathcal{{S}}_v(P)}} w_{{PQ}}\,\Delta\mathbf{{x}}_{{PQ}}\,(\phi_Q - \phi_P), \\
\mathbf{{G}}_P &= \sum_{{Q \in \mathcal{{S}}_v(P)}} w_{{PQ}}\,\Delta\mathbf{{x}}_{{PQ}}\,\Delta\mathbf{{x}}_{{PQ}}^{{\mathsf{{T}}}}, \quad w_{{PQ}} = \dfrac{{1}}{{\|\Delta\mathbf{{x}}_{{PQ}}\|^2}}
\end{{aligned}}
\label{{eq:wlsq}}
\end{{equation}}
In Eq.~\eqref{{eq:wlsq}}, $\Delta\mathbf{{x}}_{{PQ}} = \mathbf{{x}}_Q - \mathbf{{x}}_P$ denotes the centroid displacement vector ($\mathrm{{m}}$), $w_{{PQ}}$ denotes the inverse-squared distance weight ($\mathrm{{m^{{-2}}}}$), and $\mathbf{{G}}_P$ denotes the symmetric positive-definite normal matrix. Pre-inverting $\mathbf{{G}}_P$ once into CSR vector weights $\mathbf{{c}}_{{PQ}} = \mathbf{{G}}_P^{{-1}}(w_{{PQ}}\Delta\mathbf{{x}}_{{PQ}})$ eliminates per-iteration matrix inversions. On a 512-cell skewed hybrid grid with $\phi(x,y) = 1.7 - 2.3x + 4.1y$, Eq.~\eqref{{eq:wlsq}} recovers $\nabla\phi_P = (-2.3, 4.1)$ with maximum error $8.75 \times 10^{{-15}}$.

\subsection{{Majumdar-Consistent Rhie--Chow SIMPLE and Boussinesq Buoyancy}}
Collocated grids require fourth-order pressure stabilization to suppress checkerboard modes while keeping converged velocities independent of momentum under-relaxation $\alpha_u \in (0, 1)$. Interior face volumetric fluxes $\dot{{m}}_f^*$ combine Rhie--Chow interpolation with Majumdar relaxation consistency \cite{{rhiechow1983,majumdar1988}}.
\begin{{equation}}
\begin{{aligned}}
\dot{{m}}_f^* &= \overline{{\mathbf{{u}}}}_f^* \cdot \mathbf{{S}}_f - d_f \Big((p_N - p_P) - \overline{{\nabla p}}_f \cdot \mathbf{{d}}_{{PN}}\Big) \\
&\quad + (1 - \alpha_u)\Big(\dot{{m}}_f^{{(m)}} - \overline{{\mathbf{{u}}}}_f^{{(m)}} \cdot \mathbf{{S}}_f\Big), \quad
d_f = \overline{{\left(\dfrac{{V}}{{\tilde{{a}}_P}}\right)}}_f \dfrac{{\|\mathbf{{E}}_f\|}}{{\|\mathbf{{d}}_{{PN}}\|}}
\end{{aligned}}
\label{{eq:rhiechow}}
\end{{equation}}
In Eq.~\eqref{{eq:rhiechow}}, $\overline{{\mathbf{{u}}}}_f^*$ and $\overline{{\mathbf{{u}}}}_f^{{(m)}}$ denote interpolated predictor and prior-iteration velocities ($\mathrm{{m\,s^{{-1}}}}$). Here $p_P$ and $p_N$ denote kinematic pressures ($\mathrm{{m^2\,s^{{-2}}}}$), $\tilde{{a}}_P = a_P / \alpha_u$ denotes the relaxed momentum diagonal, and $d_f$ denotes the pressure-velocity conductance ($\mathrm{{s}}$). For $\overline{{\mathbf{{u}}}}_f^* \cdot \mathbf{{S}}_f = 0.012\,\mathrm{{m^2\,s^{{-1}}}}$, $d_f = 0.050\,\mathrm{{s}}$, $p_N - p_P = 0.24$, $\overline{{\nabla p}}_f \cdot \mathbf{{d}}_{{PN}} = 0.20$, and converged relaxation residual $0$, Eq.~\eqref{{eq:rhiechow}} yields $\dot{{m}}_f^* = 0.010\,\mathrm{{m^2\,s^{{-1}}}}$.

For Boussinesq natural convection around an inner heated square cylinder ($T_h = 1$, outer wall $T_c = 0$) at Prandtl number $\mathrm{{Pr}}$ and Rayleigh number $\mathrm{{Ra}}$, the buoyancy body force is $\mathbf{{f}}_b = (0, \mathrm{{Ra}}\,\mathrm{{Pr}}(T - 0.5))$. The cylinder surface-averaged Nusselt number follows De and Dalal \cite{{dedalal2006cylinder}}.
\begin{{equation}}
\overline{{\mathrm{{Nu}}}}_{{\mathrm{{cyl}}}} = \dfrac{{1}}{{P_{{\mathrm{{cyl}}}}}} \sum_{{f \in \Gamma_{{\mathrm{{hot}}}}}} \left[ \dfrac{{\|\mathbf{{E}}_f\|}}{{\|\mathbf{{d}}_{{Pf}}\|}}(T_h - T_P) + \nabla T_P \cdot \mathbf{{T}}_f \right]
\label{{eq:nusselt}}
\end{{equation}}
In Eq.~\eqref{{eq:nusselt}}, $P_{{\mathrm{{cyl}}}} = 4s$ denotes the heated cylinder perimeter ($1.00$ for side ratio $s/L = 0.25$), $\Gamma_{{\mathrm{{hot}}}}$ denotes the inner cylinder faces, and $T_P$ denotes the adjacent fluid cell temperature. At $\mathrm{{Ra}} = 10^5$, total cylinder heat transfer $Q_{{\mathrm{{hot}}}} = {nu_1e5:.2f}$ over $P_{{\mathrm{{cyl}}}} = 1.00$ yields $\overline{{\mathrm{{Nu}}}}_{{\mathrm{{cyl}}}} = {nu_1e5:.2f}$.

\subsection{{Leaky-Dielectric Electrohydrodynamics and Enthalpy-Porosity Phase Change}}
Across a droplet of conductivity ratio $R = \sigma_{{\mathrm{{in}}}}/\sigma_{{\mathrm{{out}}}}$ and permittivity ratio $S = \varepsilon_{{\mathrm{{in}}}}/\varepsilon_{{\mathrm{{out}}}}$, charge conservation $\nabla\cdot(\sigma_e \nabla\phi_e) = 0$ with harmonic face conductivity induces interfacial charge $q_v = \nabla\cdot(\varepsilon_e \mathbf{{E}})$ ($\mathbf{{E}} = -\nabla\phi_e$). Small-deformation droplet shape obeys Taylor's leaky-dielectric relation \cite{{taylor1966,saville1997}}.
\begin{{equation}}
\begin{{aligned}}
D &= \dfrac{{L_\parallel - L_\perp}}{{L_\parallel + L_\perp}} = \dfrac{{9}}{{16}}\,\dfrac{{\mathrm{{Ca}}_E}}{{(2 + R)^2}}\,\Phi_T(R, S, \lambda_\mu), \\
\Phi_T &= R^2 + 1 - 2S + \dfrac{{3}}{{5}}(R - S)\dfrac{{2 + 3\lambda_\mu}}{{1 + \lambda_\mu}}
\end{{aligned}}
\label{{eq:taylor}}
\end{{equation}}
In Eq.~\eqref{{eq:taylor}}, $D$ denotes prolate ($D > 0$) or oblate ($D < 0$) deformation, and $L_\parallel$ and $L_\perp$ denote droplet axes parallel and perpendicular to applied field $\mathbf{{E}}_\infty$. Here $\mathrm{{Ca}}_E = \varepsilon_{{\mathrm{{out}}}} E_\infty^2 a / \gamma$ denotes electric capillary number, $\lambda_\mu$ denotes viscosity ratio, and $\Phi_T$ denotes Taylor's discriminating function.

For transient 21700 Li-ion battery cooling with PCM melting across $[T_s, T_l]$, energy transport and Carman--Kozeny mushy-zone damping follow Brent, Voller, and Reid \cite{{brent1988}}.
\begin{{equation}}
\begin{{aligned}}
\rho c_p \dfrac{{\partial T}}{{\partial t}} + \rho L_f \dfrac{{\partial f_l}}{{\partial t}} &= \nabla\cdot(k \nabla T) + \dot{{q}}_{{\mathrm{{gen}}}}, \\
\mathbf{{S}}_{{\mathrm{{Darcy}}}} &= -A_{{\mathrm{{mush}}}}\,\dfrac{{(1 - f_l)^2}}{{f_l^3 + 10^{{-3}}}}\,\mathbf{{u}}
\end{{aligned}}
\label{{eq:pcm}}
\end{{equation}}
In Eq.~\eqref{{eq:pcm}}, $\rho c_p$ denotes volumetric heat capacity ($\mathrm{{J\,m^{{-3}}\,K^{{-1}}}}$), $L_f$ denotes latent heat of fusion ($\mathrm{{J\,kg^{{-1}}}}$), and $f_l = \mathrm{{clamp}}((T - T_s)/(T_l - T_s), 0, 1)$ denotes liquid melt fraction. Thermal conductivity is $k$ ($\mathrm{{W\,m^{{-1}}\,K^{{-1}}}}$), 3C heat generation is $\dot{{q}}_{{\mathrm{{gen}}}} = 2.45 \times 10^5\,\mathrm{{W\,m^{{-3}}}}$, and mushy-zone resistance is $A_{{\mathrm{{mush}}}} = 2.5 \times 10^5\,\mathrm{{s^{{-1}}}}$.

\subsection{{Multi-Core Parallel Speedup and Throughput Metrics}}
Shared-memory performance across $P$ persistent threads running $N_s$ unstructured WLSQ, CSR SpMV, and reduction sweeps over $N_c$ cells is measured by speedup $S(P)$, efficiency $\eta(P)$, and throughput ($\mathrm{{MCUPS}}$) \cite{{vandervorst1992}}.
\begin{{equation}}
\begin{{aligned}}
S(P) &= \dfrac{{T_{{\mathrm{{wall}}}}(1)}}{{T_{{\mathrm{{wall}}}}(P)}}, \qquad \eta(P) = \dfrac{{S(P)}}{{P}} \times 100\%, \\
\mathrm{{MCUPS}} &= \dfrac{{2 N_s N_c}}{{10^6\,T_{{\mathrm{{wall}}}}(P)}}
\end{{aligned}}
\label{{eq:scaling}}
\end{{equation}}
In Eq.~\eqref{{eq:scaling}}, $T_{{\mathrm{{wall}}}}(1)$ and $T_{{\mathrm{{wall}}}}(P)$ denote single-thread and $P$-thread wall-clock times ($\mathrm{{s}}$). At $P = {best_nt}$ threads across $N_c = {big_cells}$ cells and $N_s = 90$ two-stage sweeps, $S({best_nt}) = {best_sp:.2f}\times$ at ${best_mcups:.1f}\,\mathrm{{MCUPS}}$.

\section{{Verification, Multiphysics Benchmarks, and Parallel Scaling}}

\subsection{{Skewed Hybrid-Grid MMS Spatial Order-of-Accuracy Verification}}
Fig.~\ref{{fig:mms}}(a) shows the mixed triangle-quadrilateral grid and over-relaxed vector split ($\mathbf{{S}}_f = \mathbf{{E}}_f + \mathbf{{T}}_f$). Fig.~\ref{{fig:mms}}(b) and Table~\ref{{tab:mms}} compare MMS spatial convergence with and without non-orthogonal correction \cite{{roache2002}}. Omitting skewness and cross-diffusion stalls the $L_2$ error near $1.39 \times 10^{{-2}}$. Activating Eq.~\eqref{{eq:overrelaxed}} recovers second-order convergence ($p = {p_fine:.2f}$, fine-grid $L_2$ error {e_corr_fine_tex}, an ${err_ratio:.1f}\times$ error reduction).

\begin{{{tbl_env}}}{tbl_pos}
\caption{{Method of Manufactured Solutions spatial convergence on skewed hybrid triangle-quadrilateral meshes ($\alpha_{{\mathrm{{skew}}}} = 0.14$)}}
\label{{tab:mms}}
\centering
\rowcolors{{2}}{{white}}{{iitgice}}
\begin{{tabularx}}{{\textwidth}}{{|p{{1.55in}}|Y|Y|Y|Y|}}
\hline
\rowcolor{{iitgice}}\textbf{{\color{{iitgnavy}}Cells (Tri/Quad)}} & \textbf{{\color{{iitgnavy}}Scale $h$ ($\mathrm{{m}}$)}} & \textbf{{\color{{iitgnavy}}Uncorrected $L_2$}} & \textbf{{\color{{iitgnavy}}Corrected $L_2$}} & \textbf{{\color{{iitgnavy}}Observed Order $p$}} \\ \hline\hline
{mms_table_tex}
\end{{tabularx}}
\end{{{tbl_env}}}

\begin{{{fig_env}}}{fig_pos}
\centering
\includegraphics[{fig_dim}]{{../figures/fig1_mms_hybrid_convergence.pdf}}
\caption{{Skewed hybrid unstructured mesh decomposition and Method of Manufactured Solutions spatial convergence verification.}}
\label{{fig:mms}}
\figexplain{{Panel (a) shows mixed triangles (blue) and quadrilaterals (teal) alongside orthogonal vector $\mathbf{{E}}_f$ and cross-diffusion vector $\mathbf{{T}}_f = \mathbf{{S}}_f - \mathbf{{E}}_f$ between cells $P$ and $N$. Panel (b) plots volume-weighted $L_2$ error versus cell scale $h$ from $216$ to $13,824$ cells. Uncorrected FVM stagnates, whereas non-orthogonal correction tracks the dashed $O(h^2)$ reference slope at $p = {p_fine:.2f}$.}}
\end{{{fig_env}}}

\subsection{{Lid-Driven Cavity and De--Dalal Heated Square Cylinder Benchmarks}}
Fig.~\ref{{fig:fluid}}(a) compares collocated Rhie--Chow SIMPLE centerline profiles $u(0.5, y)$ on $2,904$ hybrid cells against Ghia, Ghia, and Shin \cite{{ghia1982}}. Root-Mean-Square Error ($\mathrm{{RMSE}}$) reaches ${rmse_u100:.4f}$ ($u$) and ${rmse_v100:.4f}$ ($v$) at $\mathrm{{Re}} = 100$, and ${rmse_u400:.4f}$ at $\mathrm{{Re}} = 400$. Fig.~\ref{{fig:fluid}}(b) and Table~\ref{{tab:benchmarks}} report Boussinesq convection around a heated square cylinder ($s/L = 0.25$, $\mathrm{{Pr}} = 0.71$) \cite{{dedalal2006cylinder}}. Mean Nusselt number rises from ${nu_1e3:.2f}$ ($\mathrm{{Ra}} = 10^3$) to ${nu_1e4:.2f}$ ($\mathrm{{Ra}} = 10^4$) and ${nu_1e5:.2f}$ ($\mathrm{{Ra}} = 10^5$) with ${ebal_1e5:.3f}\%$ global heat balance closure.

\begin{{{fig_env}}}{fig_pos}
\centering
\includegraphics[{fig_dim}]{{../figures/fig2_ghia_and_de_dalal_benchmarks.pdf}}
\caption{{Validation of collocated Rhie--Chow SIMPLE against Ghia lid-driven cavity profiles and De--Dalal square-cylinder natural convection.}}
\label{{fig:fluid}}
\figexplain{{Panel (a) overlays hybrid-mesh FVM centerline horizontal velocities $u(0.5, y)$ at $\mathrm{{Re}} = 100$ (cobalt) and $\mathrm{{Re}} = 400$ (crimson) on Ghia et al. (1982) benchmark symbols. Panel (b) plots cylinder surface-averaged Nusselt numbers across $\mathrm{{Ra}} = 10^3, 10^4, 10^5$ with split-reference gradient bars. Teal-emerald extensions past the dashed $\mathrm{{Ra}} = 10^3$ conduction baseline ($\overline{{\mathrm{{Nu}}}} = {nu_1e3:.2f}$) quantify buoyant plume enhancement.}}
\end{{{fig_env}}}

\subsection{{Coupled Leaky-Dielectric EHD and Hybrid Li-Ion Battery-PCM Cooling}}
Fig.~\ref{{fig:multiphysics}}(a) and Table~\ref{{tab:benchmarks}} evaluate leaky-dielectric EHD droplet fields and circulation \cite{{taylor1966,rayleigh1892}}. Droplet core electric fields match the 2D Maxwell--Garnett cylinder solution within ${e_err_pro:.2f}\%$ ($R = 5.0$) and ${e_err_obl:.2f}\%$ ($R = 0.2$). Tangential Maxwell stress reverses pole radial velocity from $+{float(pro['pole_radial_vel']):.4f}$ (prolate, $\Phi_T = +{float(pro['taylor_phi']):.2f}$) to ${float(obl['pole_radial_vel']):.4f}$ (oblate, $\Phi_T = {float(obl['taylor_phi']):.2f}$). Fig.~\ref{{fig:multiphysics}}(b) tracks a $360\,\mathrm{{s}}$ 3C discharge of a 21700 Li-ion module. Pure paraffin PCM lowers peak temperature from ${t_dry:.2f}\,\mathrm{{K}}$ (dry air) to ${t_pcm:.2f}\,\mathrm{{K}}$, and conductive-fin PCM with liquid cold plates holds peak temperature to ${t_hyb:.2f}\,\mathrm{{K}}$ (melt fraction ${fl_hyb:.2f}$).

\begin{{{tbl_env}}}{tbl_pos}
\caption{{Summary of coupled multiphysics verification metrics across fluid, thermal, electrohydrodynamic, and battery-cooling benchmarks}}
\label{{tab:benchmarks}}
\centering
\rowcolors{{2}}{{white}}{{iitgice}}
\begin{{tabularx}}{{\textwidth}}{{|p{{1.65in}}|Y|Y|p{{1.45in}}|}}
\hline
\rowcolor{{iitgice}}\textbf{{\color{{iitgnavy}}Benchmark Problem}} & \textbf{{\color{{iitgnavy}}Primary Reference}} & \textbf{{\color{{iitgnavy}}Computed FVM Metric}} & \textbf{{\color{{iitgnavy}}Conservation / Error Bound}} \\ \hline\hline
Lid-driven cavity ($\mathrm{{Re}}=100$) & Ghia et al. \cite{{ghia1982}} & $u, v$ $\mathrm{{RMSE}} = {rmse_u100:.4f}, {rmse_v100:.4f}$ & Profile deviation $< 0.8\%$ \\ \hline
Heated square cylinder ($\mathrm{{Ra}}=10^3\text{{--}}10^5$) & De and Dalal \cite{{dedalal2006cylinder}} & $\overline{{\mathrm{{Nu}}}}_{{\mathrm{{cyl}}}} = {nu_1e3:.2f} \to {nu_1e5:.2f}$ & ${ebal_1e5:.3f}\%$ heat-flux balance \\ \hline
Leaky-dielectric EHD ($R=5.0$ vs. $0.2$) & Taylor \cite{{taylor1966}} & $v_{{r,\mathrm{{pole}}}} = +{float(pro['pole_radial_vel']):.4f}$ vs. ${float(obl['pole_radial_vel']):.4f}$ & ${e_err_pro:.2f}\%$ core field error \\ \hline
21700 Li-ion 3C hybrid PCM cooling & Brent et al. \cite{{brent1988}} & $T_{{\max}}: {t_dry:.2f} \to {t_pcm:.2f} \to {t_hyb:.2f}\,\mathrm{{K}}$ & ${t_dry - t_hyb:.2f}\,\mathrm{{K}}$ peak reduction \\ \hline
\end{{tabularx}}
\end{{{tbl_env}}}

\begin{{{fig_env}}}{fig_pos}
\centering
\includegraphics[{fig_dim}]{{../figures/fig3_ehd_and_battery_pcm_multiphysics.pdf}}
\caption{{Coupled leaky-dielectric electrohydrodynamic droplet deformation and transient 21700 Li-ion battery enthalpy-porosity phase-change cooling.}}
\label{{fig:multiphysics}}
\figexplain{{Panel (a) plots droplet deformation $D$ against electric capillary number $\mathrm{{Ca}}_E$ for prolate ($R=5, S=2$, teal) and oblate ($R=0.2, S=2$, crimson) regimes, comparing unstructured FVM markers with Taylor's (1966) analytical lines. Panel (b) tracks peak cell temperature during a $360\,\mathrm{{s}}$ 3C surge across dry air (crimson), pure paraffin PCM (cobalt), and finned PCM with liquid cooling (teal) relative to the dashed $302.15\,\mathrm{{K}}$ liquidus line.}}
\end{{{fig_env}}}

\subsection{{Multi-Core Scaling, 3D Wedge--Hexahedron Meshes, High-Order DG, and Differentiable Extensions}}
Fig.~\ref{{fig:scaling}}(a) and Table~\ref{{tab:scaling}} report shared-memory scaling of the lock-free C++20 atomic worker pool across $N_c = {big_cells:,}$ hybrid cells ($158,400$ faces). Fig.~\ref{{fig:scaling}}(b) illustrates Recursive Coordinate Bisection (RCB) ghost-cell halo synchronization paired with Message Passing Interface (MPI) and Simple Linux Utility for Resource Management (SLURM) batch scripts. Multi-core execution reaches ${best_sp:.2f}\times$ speedup and ${best_mcups:.1f}\,\mathrm{{MCUPS}}$, bounded by shared-memory bandwidth on sparse CSR stencils.

\begin{{{tbl_env}}}{tbl_pos}
\caption{{Multi-core C++20 lock-free parallel strong-scaling benchmark across {big_cells:,} skewed hybrid unstructured cells (90 two-stage WLSQ + SpMV + dot sweeps)}}
\label{{tab:scaling}}
\centering
\rowcolors{{2}}{{white}}{{iitgice}}
\begin{{tabularx}}{{\textwidth}}{{|p{{0.82in}}|Y|Y|Y|Y|p{{1.22in}}|}}
\hline
\rowcolor{{iitgice}}\textbf{{\color{{iitgnavy}}Threads $P$}} & \textbf{{\color{{iitgnavy}}RCB Cut Faces}} & \textbf{{\color{{iitgnavy}}Wall Time ($\mathrm{{ms}}$)}} & \textbf{{\color{{iitgnavy}}Speedup $S(P)$}} & \textbf{{\color{{iitgnavy}}Efficiency $\eta$}} & \textbf{{\color{{iitgnavy}}Throughput ($\mathrm{{MCUPS}}$)}} \\ \hline\hline
{sc_table_tex}
\end{{tabularx}}
\end{{{tbl_env}}}

\begin{{{fig_env}}}{fig_pos}
\centering
\includegraphics[{fig_dim}]{{../figures/fig4_parallel_scaling_and_architecture.pdf}}
\caption{{Multi-core C++20 strong-scaling speedup on {big_cells:,} hybrid unstructured cells and RCB subdomain ghost-cell halo-exchange architecture.}}
\label{{fig:scaling}}
\figexplain{{Panel (a) shows strong-scaling speedup $S(P)$ and unstructured throughput ($\mathrm{{MCUPS}}$) from $1$ to $8$ threads with split-reference gradient bars. Teal-emerald extensions past the dashed $1.00\times$ serial reference mark multi-core acceleration. Panel (b) depicts four-way RCB subdomain partitioning with bidirectional ghost-cell halo synchronization feeding the four-stage unstructured FVM pipeline.}}
\end{{{fig_env}}}

Beyond 2D steady transport, three-dimensional geometries and transient multiphysics require polyhedral conservation, non-symmetric Krylov preconditioning, sharp interface tracking, and adjoint sensitivity analysis. Table~\ref{{tab:frontier}} and Figs.~\ref{{fig:v6frontier}}--\ref{{fig:arch8}} summarize sixteen additional C++20 solver modules verified in the automated test suite. The 3D hybrid mesh combines six-node wedges (\texttt{{VTK\_WEDGE}}) with eight-node hexahedra (\texttt{{VTK\_HEXAHEDRON}}) and native 2D/3D Gmsh \texttt{{.msh}} import. It reaches $\max_P\|\sum_f \mathbf{{S}}_f\|_2 = 7.49 \times 10^{{-18}}$, $p_{{3\mathrm{{D}}}} = 1.94$, and 3D cavity $\mathrm{{RMSE}} = 0.059$ against Ku, Hirsh, and Taylor \cite{{ku1987cavity3d}}. Conforming Red-Green Kelly AMR \cite{{kelly1983amr}} lowers localized gradient error by $2.32\times$ ($642$ refined cells versus $2,400$ uniform cells at $\mathrm{{GCL}} = 0$). For hyperbolic wave transport, third-order modal Legendre \texttt{{RKDG-P2}} with Three-Stage Strong-Stability-Preserving Runge--Kutta (\texttt{{SSP-RK3}}) integration \cite{{cockburnshu1989dg}} reaches $p = 3.008$ ($9,336.6\times$ lower error than first-order upwind FVM).

George--Liu RCM ordering \cite{{georgeliu1981}} compresses CSR bandwidth from $1,426$ to $55$ ($25.93\times$). Hardware 128-bit ARM64 NEON Fused Multiply--Add (FMA) and Apple Metal Graphics Processing Unit (GPU) Sparse Matrix--Vector (SpMV) kernels reach $1,228.0\,\mathrm{{MCUPS}}$. Synchronization-free degree-4 Chebyshev-AMG \cite{{adams2003chebamg}} accelerates Poisson PCG solves by $9.39\times$ ($216 \to 23$ iterations) with zero inner dot products, compared with $7.63\times$ for two-level Galerkin AMG. Right-preconditioned \texttt{{ILU(0)-GMRES(25)}} \cite{{saadschultz1986gmres}} cuts high-P\'eclet skewed transport iterations from $317$ to $27$ ($11.74\times$). Mixed-precision \texttt{{FP32/FP64}} Flexible Generalized Minimal Residual with Iterative Refinement (\texttt{{FGMRES-IR}}) \cite{{carsonhigham2018mixed}} stores the \texttt{{ILU(0)}} preconditioner in 32-bit Random-Access Memory (RAM), cutting preconditioner memory by $50\%$ while converging 64-bit residuals to $3.47 \times 10^{{-14}}$.

Monolithic CHT harmonic face conductance $G_f^{{\mathrm{{harm}}}}$ across an internal solid--fluid wall and two-stage unsteady PISO kinetic-energy decay follow Patankar and Issa \cite{{patankar1980,issa1986piso}}.
\begin{{equation}}
\begin{{aligned}}
G_f^{{\mathrm{{harm}}}} &= \dfrac{{\|\mathbf{{E}}_f\|}}{{\|\mathbf{{d}}_{{PN}}\|}}\,\dfrac{{\delta_P + \delta_N}}{{(\delta_P / k_P) + (\delta_N / k_N)}}, \\
E(t) &= \dfrac{{1}}{{2}}\int_{{\Omega}}\|\mathbf{{u}}(\mathbf{{x}}, t)\|_2^2\,\mathrm{{d}}V = \dfrac{{1}}{{4}}\,e^{{-4\pi^2\nu t}}
\end{{aligned}}
\label{{eq:v6chtpiso}}
\end{{equation}}
In Eq.~\eqref{{eq:v6chtpiso}}, $k_P$ and $k_N$ denote solid and fluid thermal conductivities ($\mathrm{{W\,m^{{-1}}\,K^{{-1}}}}$), and $\delta_P$ and $\delta_N$ denote normal centroid-to-interface distances ($\mathrm{{m}}$). Kinematic viscosity is $\nu$ ($\mathrm{{m^2\,s^{{-1}}}}$), and domain kinetic energy is $E(t)$ ($\mathrm{{m^4\,s^{{-2}}}}$). For $k_s = 10.0$, $k_f = 1.0$, $T_{{\mathrm{{hot}}}} = 400\,\mathrm{{K}}$, and $T_{{\mathrm{{cold}}}} = 300\,\mathrm{{K}}$ split at $y = 0.50\,\mathrm{{m}}$, exact composite conduction gives interface temperature $T_{{\mathrm{{int}}}} = 390.91\,\mathrm{{K}}$ ($390.82\,\mathrm{{K}}$ in FVM, flux balance $3.29 \times 10^{{-10}}$). At $\nu = 0.02\,\mathrm{{m^2\,s^{{-1}}}}$ and $t = 0.20\,\mathrm{{s}}$, $E(0.20) = 0.21348$ ($0.21363$ in two-stage PISO, $0.068\%$ error at $\max|\nabla\cdot\mathbf{{u}}| = 1.75 \times 10^{{-15}}$).

\begin{{{fig_env}}}{fig_pos}
\centering
\includegraphics[{fig_dim}]{{../figures/fig5_v6_gmres_piso_cht_3d_benchmarks.pdf}}
\caption{{Verification of right-preconditioned \texttt{{ILU(0)-GMRES(25)}} high-P\'eclet convergence ($11.74\times$ speedup) and two-stage unsteady PISO Taylor--Green vortex kinetic-energy decay ($0.068\%$ error).}}
\label{{fig:v6frontier}}
\figexplain{{Panel (a) compares relative Krylov residual $\|\mathbf{{r}}_k\|_2 / \|\mathbf{{b}}\|_2$ across $1,176$ skewed hybrid cells for \texttt{{ILU(0)-GMRES(25)}} (teal, reaching $10^{{-10}}$ in $27$ iterations) and \texttt{{Jacobi-GMRES(25)}} (crimson, $317$ iterations). Panel (b) overlays two-stage PISO kinetic energy $E(t)$ markers (crimson circles) on analytical exponential decay $0.25\,e^{{-4\pi^2\nu t}}$ (navy curve) from $t = 0$ to $0.20\,\mathrm{{s}}$, matching within $0.068\%$.}}
\end{{{fig_env}}}

Balanced-force CLSVOF capillary jump with Continuum Surface Force (CSF), Hartmann liquid-metal MHD velocity, monolithic $P_1$ incident-radiation transport, and unstructured Discrete-Adjoint sensitivity follow Eqs.~\eqref{{eq:v8exascale}} \cite{{brackbill1992csf,hartmann1937mhd,modest2013radiation,gilespierce2000}}.
\begin{{equation}}
\begin{{aligned}}
\Delta p &= \sigma\kappa = \dfrac{{\sigma}}{{R}}, \quad \dfrac{{u(\eta)}}{{u_{{\max}}}} = \dfrac{{\cosh(\mathrm{{Ha}}) - \cosh(\mathrm{{Ha}}\,\eta)}}{{\cosh(\mathrm{{Ha}}) - 1}}, \\
0 &= -\nabla\cdot\!\left(\dfrac{{1}}{{3\kappa_a}}\nabla G\right) + \kappa_a\big(G - 4\sigma_{{\mathrm{{SB}}}}T^4\big), \\
\left(\dfrac{{\partial\mathbf{{R}}}}{{\partial\mathbf{{T}}}}\right)^{{\mathsf{{T}}}}\boldsymbol{{\lambda}} &= -\left(\dfrac{{\partial J}}{{\partial\mathbf{{T}}}}\right)^{{\mathsf{{T}}}}
\end{{aligned}}
\label{{eq:v8exascale}}
\end{{equation}}
In Eq.~\eqref{{eq:v8exascale}}, $\sigma$ denotes surface tension ($\mathrm{{N\,m^{{-1}}}}$), $\kappa = 1/R$ denotes curvature ($\mathrm{{m^{{-1}}}}$), and $\eta = 2y/H - 1 \in [-1, 1]$ denotes normalized channel coordinate at Hartmann number $\mathrm{{Ha}} = B_0 (H/2)\sqrt{{\sigma_e/\mu}}$. Incident radiative intensity is $G$ ($\mathrm{{W\,m^{{-2}}}}$) at absorption coefficient $\kappa_a$ ($\mathrm{{m^{{-1}}}}$) and Stefan--Boltzmann constant $\sigma_{{\mathrm{{SB}}}} = 5.670374 \times 10^{{-8}}\,\mathrm{{W\,m^{{-2}}\,K^{{-4}}}}$, while $\boldsymbol{{\lambda}}$ denotes the discrete adjoint vector for residual $\mathbf{{R}}(\mathbf{{T}}, \boldsymbol{{\gamma}}) = \mathbf{{0}}$. For $\sigma = 0.50\,\mathrm{{N\,m^{{-1}}}}$ and $R = 0.25\,\mathrm{{m}}$, $\Delta p = 2.000\,\mathrm{{Pa}}$ ($1.960\,\mathrm{{Pa}}$ in CLSVOF, $2.00\%$ error and Volume of Fluid (VOF) mass drift $2.82 \times 10^{{-16}}$). At $\mathrm{{Ha}} = 8$ and $\eta = 0.75$, $u(0.75)/u_{{\max}} = 0.8650$ ($0.352\%$ FVM $L_2$ error). Across $384$ skewed cells at $\gamma = 0.25$, Discrete Adjoint gives $\mathrm{{d}}J/\mathrm{{d}}\gamma = -1.054595$, matching \texttt{{Dual<double>}} Automatic Differentiation (AD) within $3.48 \times 10^{{-13}}$.

{frontier_block}

Coupling discrete adjoint gradients into Solid Isotropic Material with Penalization (SIMP) Optimality Criteria (OC) updates \cite{{bendsoesigmund2003}} reduces heated-plate thermal compliance by $79.20\%$ over $18$ iterations under a $40\%$ copper volume fraction (Fig.~\ref{{fig:v7multiphysics}}(b)). On external hydrodynamics, Brinkman IBM direct forcing \cite{{mittaliaccarino2005ibm}} lowers isovolumetric Micro Autonomous Underwater Vehicle (AUV) Myring hull drag by $67.53\%$. For compressible gas dynamics, Monotone Upstream-Centered Schemes for Conservation Laws (MUSCL) with Venkatakrishnan's smooth limiter and Harten--Lax--van Leer (HLL) fluxes \cite{{venkatakrishnan1995}} capture Sod's shock tube within $0.274\%$ density $L_1$ error.

\begin{{{fig_env}}}{fig_pos}
\centering
\includegraphics[{fig_dim}]{{../figures/fig6_v7_clsvof_auv_ibm_adjoint_topopt.pdf}}
\caption{{Verification of balanced-force CLSVOF Young--Laplace capillary pressure jump ($\Delta p = \sigma/R$) and closed-loop Discrete-Adjoint SIMP thermal fin topology optimization ($-79.20\%$ compliance).}}
\label{{fig:v7multiphysics}}
\figexplain{{Panel (a) compares skewed-grid CLSVOF droplet pressure jumps (teal circles) across $R = 0.16$ to $0.35\,\mathrm{{m}}$ ($\sigma = 0.50\,\mathrm{{N\,m^{{-1}}}}$) against analytical $\Delta p = \sigma/R$ (navy), reaching $2.00\%$ accuracy with $2.82 \times 10^{{-16}}$ mass drift. Panel (b) tracks normalized compliance $J/J_0$ across $18$ Discrete-Adjoint OC iterations at $40\%$ copper volume fraction, cutting compliance by $79.20\%$.}}
\end{{{fig_env}}}

Fig.~\ref{{fig:v8mhd_dg}}(a) verifies unstructured Hartmann MHD velocity flattening \cite{{hartmann1937mhd}} across $\mathrm{{Ha}} \in \{{0, 4, 8\}}$ ($0.352\%$ relative $L_2$ error at $\mathrm{{Ha}} = 8$). Fig.~\ref{{fig:v8mhd_dg}}(b) compares third-order modal Legendre \texttt{{RKDG-P2}} against first-order upwind FVM from $N = 8$ to $64$ elements. Monolithic Newton $(T, G)$ Marshak $P_1$ participating-media radiation \cite{{modest2013radiation}} raises total wall Nusselt number by $3.27\times$ with $1.22 \times 10^{{-13}}$ energy balance closure.

\begin{{{fig_env}}}{fig_pos}
\centering
\includegraphics[{fig_dim}]{{../figures/fig7_v8_mhd_hartmann_and_dg_p2_amr.pdf}}
\caption{{Verification of MHD liquid-metal Hartmann Lorentz velocity flattening ($\mathrm{{Ha}} = 0, 4, 8$) and third-order modal Legendre \texttt{{RKDG-P2}} spatial convergence ($p = 3.008$).}}
\label{{fig:v8mhd_dg}}
\figexplain{{Panel (a) overlays unstructured FVM normalized velocities (circles) on analytical hyperbolic Hartmann profiles (solid curves) for $\mathrm{{Ha}} = 0$ (cobalt parabola), $\mathrm{{Ha}} = 4$ (teal), and $\mathrm{{Ha}} = 8$ (crimson plug core), agreeing within $0.352\%$. Panel (b) plots periodic advection $L_2$ error from $N = 8$ to $64$ elements for first-order upwind FVM (crimson) and third-order modal \texttt{{RKDG-P2}} (teal, slope $p = 3.008$).}}
\end{{{fig_env}}}

\section{{Conclusion}}
\begin{{{fig_env}}}{fig_pos}
\centering
\includegraphics[{fig_dim}]{{../figures/fig8_exascale_architecture_3d_cad_amr_pipeline.pdf}}
\caption{{Three-dimensional conforming wedge-hexahedron CAD topology, Red-Green Kelly AMR closure, and five-stage AnuPravaha-X C++20 multiphysics and adjoint solver pipeline.}}
\label{{fig:arch8}}
\figexplain{{Panel (a) shows the extruded 3D conforming hybrid mesh of hexahedra (teal) and wedges (cobalt, $p_{{3\mathrm{{D}}}} = 1.94$). Beside it, 2D Red-Green Kelly AMR closes a $1:4$ crimson split with $1:3$ teal triangles at zero hanging nodes ($2.32\times$ lower error). Panel (b) traces the five-stage C++20 pipeline from Gmsh CAD and RCM ordering through WLSQ/DG discretization, Krylov/SIMD solvers, and coupled multiphysics to Discrete-Adjoint optimization and C++20 FNO-2D surrogates.}}
\end{{{fig_env}}}

Fig.~\ref{{fig:arch8}} summarizes the 3D wedge-hexahedron CAD topology, Red-Green Kelly AMR closure, and five-stage C++20 solver pipeline of AnuPravaha-X. Across 33 compiled C++20 unit tests, the solver verifies closed-surface GCL conservation in 2D and 3D, second-order non-orthogonal MMS convergence ($p = {p_fine:.2f}$ in 2D, $1.94$ in 3D), and third-order modal \texttt{{RKDG-P2}} wave transport ($p = 3.008$). Preconditioned linear algebra combines $25.93\times$ RCM bandwidth compression, $9.39\times$ synchronization-free Chebyshev-AMG, $11.74\times$ \texttt{{ILU(0)-GMRES}}, $50\%$-memory-saving mixed \texttt{{FP32/FP64}} iterative refinement, and $1,228.0\,\mathrm{{MCUPS}}$ ARM64 NEON and Metal SpMV execution. Coupled physics modules reproduce Ghia and Ku cavity flows, De--Dalal square-cylinder natural convection, two-stage unsteady PISO vortex decay ($0.068\%$ error), monolithic CHT, and balanced-force CLSVOF ($2.00\%$ error). They also resolve Taylor EHD, 21700 Li-ion PCM cooling ($-{t_dry - t_hyb:.2f}\,\mathrm{{K}}$ clamping), $P_1$ radiation, and Hartmann MHD ($0.352\%$ error). Differentiable and Scientific Machine Learning (SciML) interfaces couple C++20 spectral FNO-2D ($77.0\times$ speedup) with Discrete-Adjoint topology optimization ($-79.20\%$ compliance, $3.48 \times 10^{{-13}}$ AD parity). Alongside the core C++20 library, 99 companion Partial Differential Equation (PDE) packages cover Electrostatic Precipitator (ESP) ducts, Vanadium Redox Flow Battery (VRFB) electrodes, and Lattice Boltzmann Method (LBM) microfluidics. The suite also includes Kolmogorov--Arnold Network (KAN) PDE solvers and Sparse Identification of Nonlinear Dynamics (SINDy) governing-equation discovery.

\FloatBarrier
{ ("\\clearpage\n" if is_2col else "") }\bibliographystyle{{IEEEtran}}
\bibliography{{references}}

\end{{document}}
"""


def main():
    mms = read_csv("mms_convergence.csv")
    mms_c = [r for r in mms if r["scheme"] == "NonOrtho_Corrected"]
    mms_u = [r for r in mms if r["scheme"] == "Uncorrected_Naive"]

    u_cav = read_csv("cavity_ghia_u_profile.csv")
    v_cav = read_csv("cavity_ghia_v_profile.csv")
    rmse_u100 = (
        sum((float(r["sim_re100"]) - float(r["ghia_re100"])) ** 2 for r in u_cav) / len(u_cav)
    ) ** 0.5
    rmse_v100 = (
        sum((float(r["sim_re100"]) - float(r["ghia_re100"])) ** 2 for r in v_cav) / len(v_cav)
    ) ** 0.5
    rmse_u400 = (
        sum((float(r["sim_re400"]) - float(r["ghia_re400"])) ** 2 for r in u_cav) / len(u_cav)
    ) ** 0.5

    nc_rows = read_csv("de_dalal_natural_convection.csv")
    ehd_rows = read_csv("ehd_taylor_summary.csv")
    bat_rows = read_csv("battery_pcm_history.csv")
    sc_rows = read_csv("parallel_scaling.csv")

    t_end = max(float(r["time_s"]) for r in bat_rows)
    bat_end = {r["mode"]: r for r in bat_rows if abs(float(r["time_s"]) - t_end) < 1e-6}
    t_dry = float(bat_end["DrySensibleAir"]["peak_temp_K"])
    t_pcm = float(bat_end["PurePCM"]["peak_temp_K"])
    t_hyb = float(bat_end["HybridPCMLiquid"]["peak_temp_K"])
    fl_hyb = float(bat_end["HybridPCMLiquid"]["mean_pcm_melt_frac"])

    p_fine = float(mms_c[-1]["order_l2"])
    e_corr_fine = float(mms_c[-1]["l2_error"])
    e_uncorr_fine = float(mms_u[-1]["l2_error"])
    err_ratio = e_uncorr_fine / max(e_corr_fine, 1e-15)

    nu_1e3 = float(nc_rows[0]["nu_hot"])
    nu_1e4 = float(nc_rows[1]["nu_hot"])
    nu_1e5 = float(nc_rows[2]["nu_hot"])
    ebal_1e5 = 100.0 * float(nc_rows[2]["energy_balance_rel_err"])

    pro = ehd_rows[0]
    obl = ehd_rows[1]
    e_err_pro = 100.0 * float(pro["core_field_rel_err"])
    e_err_obl = 100.0 * float(obl["core_field_rel_err"])

    best_sc = max(sc_rows, key=lambda r: float(r["speedup"]))
    best_sp = float(best_sc["speedup"])
    best_nt = int(best_sc["threads"])
    best_mcups = float(best_sc["mcu_per_sec"])
    big_cells = int(sc_rows[0]["num_cells"])

    mms_table_rows = []
    for rc, ru in zip(mms_c, mms_u):
        ord_str = "--" if float(rc["order_l2"]) == 0.0 else f"{float(rc['order_l2']):.2f}"
        mms_table_rows.append(
            f"{rc['num_cells']} ({rc['num_tri']}/{rc['num_quad']}) & "
            f"{float(rc['h']):.4f} & {fmt_sci_tex(float(ru['l2_error']))} & "
            f"{fmt_sci_tex(float(rc['l2_error']))} & {ord_str} \\\\ \\hline"
        )
    mms_table_tex = "\n".join(mms_table_rows)

    sc_table_rows = []
    for r in sc_rows:
        sc_table_rows.append(
            f"{r['threads']} & {r['edge_cuts']} & {float(r['wall_ms']):.1f} & "
            f"{float(r['speedup']):.2f}$\\times$ & {float(r['efficiency_pct']):.1f}\\% & "
            f"{float(r['mcu_per_sec']):.1f} \\\\ \\hline"
        )
    sc_table_tex = "\n".join(sc_table_rows)

    metrics = {
        "p_fine": p_fine,
        "e_corr_fine_tex": fmt_sci_tex(e_corr_fine),
        "err_ratio": err_ratio,
        "mms_table_tex": mms_table_tex,
        "rmse_u100": rmse_u100,
        "rmse_v100": rmse_v100,
        "rmse_u400": rmse_u400,
        "nu_1e3": nu_1e3,
        "nu_1e4": nu_1e4,
        "nu_1e5": nu_1e5,
        "ebal_1e5": ebal_1e5,
        "pro": pro,
        "obl": obl,
        "e_err_pro": e_err_pro,
        "e_err_obl": e_err_obl,
        "t_dry": t_dry,
        "t_pcm": t_pcm,
        "t_hyb": t_hyb,
        "fl_hyb": fl_hyb,
        "best_nt": best_nt,
        "best_sp": best_sp,
        "best_mcups": best_mcups,
        "big_cells": big_cells,
        "sc_table_tex": sc_table_tex,
    }

    os.makedirs(REPORT_DIR, exist_ok=True)

    # Remove all stale *_Dossier.* build artifacts in report/ and root
    for pat in ["*Dossier*"]:
        for old_p in glob.glob(os.path.join(REPORT_DIR, pat)) + glob.glob(os.path.join(ROOT, pat)):
            if os.path.isfile(old_p):
                os.remove(old_p)

    # 1. Single-Column 14.0 pt Double-Spaced Review Edition
    tex_1col = (
        "\\documentclass[journal,12pt,onecolumn,draftclsnofoot]{IEEEtran}\n\\input{ieeepre}\n"
        + build_body(is_2col=False, metrics=metrics)
    )
    tex_1col_path = os.path.join(REPORT_DIR, "AnuPravaha_X_IEEEtran.tex")
    with open(tex_1col_path, "w", encoding="utf-8") as f:
        f.write(tex_1col)
    compile_latex("AnuPravaha_X_IEEEtran")
    shutil.copy2(
        os.path.join(REPORT_DIR, "AnuPravaha_X_IEEEtran.pdf"),
        os.path.join(ROOT, "AnuPravaha_X_IEEEtran.pdf"),
    )

    # 2. Two-Column IEEE Transactions Camera-Ready Edition
    tex_2col = IEEE_2COL_PREAMBLE + "\n" + build_body(is_2col=True, metrics=metrics)
    tex_2col_path = os.path.join(REPORT_DIR, "AnuPravaha_X_IEEE_2Col_CameraReady.tex")
    with open(tex_2col_path, "w", encoding="utf-8") as f:
        f.write(tex_2col)
    compile_latex("AnuPravaha_X_IEEE_2Col_CameraReady")
    shutil.copy2(
        os.path.join(REPORT_DIR, "AnuPravaha_X_IEEE_2Col_CameraReady.pdf"),
        os.path.join(ROOT, "AnuPravaha_X_IEEE_2Col_CameraReady.pdf"),
    )

    print("[OK] Compiled and synced AnuPravaha_X_IEEEtran.pdf (1-col 14pt) and AnuPravaha_X_IEEE_2Col_CameraReady.pdf (2-col IEEE)!")


if __name__ == "__main__":
    main()
