#!/usr/bin/env python3
"""
Build an editable, 14.0 pt Times New Roman Microsoft Word (.docx) Manuscript
(`report/AnuPravaha_X_IEEEtran.docx` & MD5-synced root copy) with:
  - Dedicated Page-1 Title & Plain Author Attribution (`Arpan Nishu` & `Nanda Kishore`, IIT Guwahati),
  - `Abstract` and `Index Terms` starting cleanly on Page 2,
  - 14.0 pt Times New Roman (`2.0x` double spacing), Bold Upright Headings, Arctic-Slate & Royal Academic Palette
    (`#1B365D` Navy, `#183153` Deep Sapphire Ink; strictly zero `#000000` or `auto` anywhere in OOXML),
  - Native OOXML superscripts/subscripts (`^{...}`, `_{...}`) with zero raw `^`, `_`, or `1.44e-02` computer floats,
  - Complete 62-entry List of Abbreviations (Table 1), All-Borders Tables (`#1B365D`, `0.6 pt`) with `Table 1:` captions,
  - Embedded 240-DPI figures (`figures/fig1..fig8.png`) with standalone `Figure explanation:` below each figure,
  - Complete 31-entry References section and natural engineering prose (`<= 34` words per sentence).
"""

import csv
import math
import os
import re
import shutil
import zipfile

import docx
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import nsdecls, qn
from docx.shared import Inches, Pt, RGBColor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RESULTS_DIR = os.path.join(ROOT, "results")
FIGURES_DIR = os.path.join(ROOT, "figures")
REPORT_DIR = os.path.join(ROOT, "report")

NAVY_HEX = "1B365D"
INK_HEX = "183153"
ICE_HEX = "F4F7FB"
NAVY = RGBColor(0x1B, 0x36, 0x5D)
INK = RGBColor(0x18, 0x31, 0x53)

_RICH_TOKEN_RE = re.compile(r"(\^\{[^{}]+\}|_\{[^{}]+\})")


def read_csv(name):
    with open(os.path.join(RESULTS_DIR, name), "r", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def fmt_sci_rich(val):
    if val == 0.0:
        return "0.00"
    exp = int(math.floor(math.log10(abs(val))))
    mant = val / (10.0 ** exp)
    exp_str = f"\u2212{abs(exp)}" if exp < 0 else str(exp)
    return f"{mant:.2f} \u00d7 10^{{{exp_str}}}"


def style_run(run, size_pt=14.0, bold=False, color=INK, vert_align=None):
    run.font.name = "Times New Roman"
    run.font.size = Pt(size_pt)
    run.font.bold = bold
    run.font.italic = False
    run.font.color.rgb = color
    rPr = run._r.get_or_add_rPr()
    rFonts = rPr.find(qn("w:rFonts"))
    if rFonts is None:
        rFonts = OxmlElement("w:rFonts")
        rPr.append(rFonts)
    for attr in ("w:ascii", "w:hAnsi", "w:cs", "w:eastAsia"):
        rFonts.set(qn(attr), "Times New Roman")
    if vert_align in ("superscript", "subscript"):
        va = rPr.find(qn("w:vertAlign"))
        if va is None:
            va = OxmlElement("w:vertAlign")
            rPr.append(va)
        va.set(qn("w:val"), vert_align)


def add_rich_runs(p, text, size_pt=14.0, bold=False, color=INK):
    for part in _RICH_TOKEN_RE.split(str(text)):
        if not part:
            continue
        if part.startswith("^{") and part.endswith("}"):
            r = p.add_run(part[2:-1])
            style_run(r, size_pt=size_pt, bold=bold, color=color, vert_align="superscript")
        elif part.startswith("_{") and part.endswith("}"):
            r = p.add_run(part[2:-1])
            style_run(r, size_pt=size_pt, bold=bold, color=color, vert_align="subscript")
        else:
            r = p.add_run(part)
            style_run(r, size_pt=size_pt, bold=bold, color=color)


def add_body_para(doc, text, bold_prefix=None, align=WD_ALIGN_PARAGRAPH.JUSTIFY, space_after=8, line_spacing=2.0):
    p = doc.add_paragraph()
    p.alignment = align
    pf = p.paragraph_format
    pf.line_spacing = line_spacing
    pf.space_before = Pt(0)
    pf.space_after = Pt(space_after)
    if bold_prefix:
        add_rich_runs(p, bold_prefix, size_pt=14.0, bold=True, color=NAVY)
    add_rich_runs(p, text, size_pt=14.0, bold=False, color=INK)
    return p


def add_heading_para(doc, text, size_pt=16.0):
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.LEFT
    pf = p.paragraph_format
    pf.line_spacing = 1.5
    pf.space_before = Pt(14)
    pf.space_after = Pt(6)
    add_rich_runs(p, text, size_pt=size_pt, bold=True, color=NAVY)
    return p


def style_callout_box(p, border_hex=NAVY_HEX, fill_hex=ICE_HEX):
    pPr = p._p.get_or_add_pPr()
    pBdr = parse_xml(
        f'<w:pBdr {nsdecls("w")}>'
        f'<w:left w:val="single" w:sz="24" w:space="10" w:color="{border_hex}"/>'
        f'<w:top w:val="single" w:sz="4" w:space="6" w:color="CBD5E1"/>'
        f'<w:right w:val="single" w:sz="4" w:space="10" w:color="CBD5E1"/>'
        f'<w:bottom w:val="single" w:sz="4" w:space="6" w:color="CBD5E1"/>'
        f"</w:pBdr>"
    )
    shd = parse_xml(f'<w:shd {nsdecls("w")} w:val="clear" w:color="{INK_HEX}" w:fill="{fill_hex}"/>')
    pPr.append(pBdr)
    pPr.append(shd)


def add_formula_band(doc, eq_text, explanation_text):
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.line_spacing = 1.6
    p.paragraph_format.space_before = Pt(8)
    p.paragraph_format.space_after = Pt(6)
    style_callout_box(p, border_hex=NAVY_HEX, fill_hex=ICE_HEX)
    add_rich_runs(p, eq_text, size_pt=14.0, bold=True, color=NAVY)
    add_body_para(doc, explanation_text, space_after=8)


def set_cell_shading(cell, hex_color):
    shd = parse_xml(f'<w:shd {nsdecls("w")} w:fill="{hex_color}"/>')
    cell._tc.get_or_add_tcPr().append(shd)


def set_all_borders_navy(table):
    tblPr = table._tbl.tblPr
    borders = parse_xml(
        f'<w:tblBorders {nsdecls("w")}>'
        f'<w:top w:val="single" w:sz="6" w:space="0" w:color="{NAVY_HEX}"/>'
        f'<w:left w:val="single" w:sz="6" w:space="0" w:color="{NAVY_HEX}"/>'
        f'<w:bottom w:val="single" w:sz="6" w:space="0" w:color="{NAVY_HEX}"/>'
        f'<w:right w:val="single" w:sz="6" w:space="0" w:color="{NAVY_HEX}"/>'
        f'<w:insideH w:val="single" w:sz="6" w:space="0" w:color="{NAVY_HEX}"/>'
        f'<w:insideV w:val="single" w:sz="6" w:space="0" w:color="{NAVY_HEX}"/>'
        f"</w:tblBorders>"
    )
    tblPr.append(borders)


def add_styled_table(doc, caption_num, caption_details, headers, rows):
    cap = doc.add_paragraph()
    cap.alignment = WD_ALIGN_PARAGRAPH.LEFT
    cap.paragraph_format.line_spacing = 1.5
    cap.paragraph_format.space_before = Pt(10)
    cap.paragraph_format.space_after = Pt(4)
    add_rich_runs(cap, f"Table {caption_num}: ", size_pt=14.0, bold=True, color=NAVY)
    add_rich_runs(cap, caption_details, size_pt=14.0, bold=False, color=INK)

    tbl = doc.add_table(rows=1 + len(rows), cols=len(headers))
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    set_all_borders_navy(tbl)

    # Repeat header row across page breaks in Word
    trPr = tbl.rows[0]._tr.get_or_add_trPr()
    trPr.append(OxmlElement("w:tblHeader"))

    for j, htxt in enumerate(headers):
        cell = tbl.cell(0, j)
        set_cell_shading(cell, ICE_HEX)
        p = cell.paragraphs[0]
        p.paragraph_format.line_spacing = 1.3
        add_rich_runs(p, htxt, size_pt=14.0, bold=True, color=NAVY)

    for i, row in enumerate(rows, start=1):
        for j, val in enumerate(row):
            cell = tbl.cell(i, j)
            if i % 2 == 0:
                set_cell_shading(cell, "F8FAFD")
            p = cell.paragraphs[0]
            p.paragraph_format.line_spacing = 1.3
            add_rich_runs(p, str(val), size_pt=14.0, bold=(j == 0), color=(NAVY if j == 0 else INK))


def add_figure_block(doc, fig_num, png_name, caption_text, explanation_text):
    p_img = doc.add_paragraph()
    p_img.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p_img.paragraph_format.space_before = Pt(10)
    p_img.paragraph_format.space_after = Pt(4)
    run_img = p_img.add_run()
    run_img.add_picture(os.path.join(FIGURES_DIR, png_name), width=Inches(6.3))

    p_cap = doc.add_paragraph()
    p_cap.alignment = WD_ALIGN_PARAGRAPH.LEFT
    p_cap.paragraph_format.line_spacing = 1.5
    p_cap.paragraph_format.space_after = Pt(4)
    add_rich_runs(p_cap, f"Figure {fig_num}: ", size_pt=14.0, bold=True, color=NAVY)
    add_rich_runs(p_cap, caption_text, size_pt=14.0, bold=False, color=INK)

    add_body_para(doc, explanation_text, bold_prefix="Figure explanation: ", space_after=10)


def scrub_pure_black_from_docx_xml(docx_path):
    """Enforce zero pure-black/auto colors, >= 14.0 pt (w:sz >= 28), and Times New Roman across all DOCX OOXML."""
    tmp_path = docx_path + ".tmp"
    with zipfile.ZipFile(docx_path, "r") as zin, zipfile.ZipFile(tmp_path, "w", zipfile.ZIP_DEFLATED) as zout:
        for item in zin.infolist():
            data = zin.read(item.filename)
            if item.filename.endswith(".xml"):
                txt = data.decode("utf-8")
                txt = txt.replace("000000", INK_HEX)
                txt = re.sub(r'w:fill="auto"', 'w:fill="FFFFFF"', txt)
                txt = re.sub(r'w:color="auto"', f'w:color="{INK_HEX}"', txt)
                txt = re.sub(r'(<w:color\b[^>]*?\bw:val=)"auto"', rf'\1"{INK_HEX}"', txt)
                txt = re.sub(r'(\bcolor=)"auto"', rf'\1"{INK_HEX}"', txt)
                txt = txt.replace("Courier New", "Times New Roman").replace('"Courier"', '"Times New Roman"')
                txt = re.sub(
                    r'(<w:sz(?:Cs)?\s+w:val=")(\d+)(")',
                    lambda m: f"{m.group(1)}{max(28, int(m.group(2)))}{m.group(3)}",
                    txt,
                )
                data = txt.encode("utf-8")
            zout.writestr(item, data)
    os.replace(tmp_path, docx_path)


def main():
    mms_all = read_csv("mms_convergence.csv")
    mms = [r for r in mms_all if r["scheme"] == "NonOrtho_Corrected"]
    mms_u = [r for r in mms_all if r["scheme"] == "Uncorrected_Naive"]
    nc_rows = read_csv("de_dalal_natural_convection.csv")
    ehd_rows = read_csv("ehd_taylor_summary.csv")
    bat_rows = read_csv("battery_pcm_history.csv")
    sc_rows = read_csv("parallel_scaling.csv")

    t_end = max(float(r["time_s"]) for r in bat_rows)
    bat_end = {r["mode"]: r for r in bat_rows if abs(float(r["time_s"]) - t_end) < 1e-6}

    doc = docx.Document()
    for sec in doc.sections:
        sec.top_margin = Inches(1.0)
        sec.bottom_margin = Inches(1.0)
        sec.left_margin = Inches(1.0)
        sec.right_margin = Inches(1.0)

    normal = doc.styles["Normal"]
    normal.font.name = "Times New Roman"
    normal.font.size = Pt(14.0)
    normal.font.color.rgb = INK

    # ---------------- PAGE 1: DEDICATED COVER PAGE (PLAIN AUTHOR NAMES ONLY) ----------------
    p_title = doc.add_paragraph()
    p_title.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p_title.paragraph_format.line_spacing = 1.4
    p_title.paragraph_format.space_before = Pt(36)
    p_title.paragraph_format.space_after = Pt(18)
    add_rich_runs(
        p_title,
        "AnuPravaha-X: A Two- and Three-Dimensional C++20 Parallel and Differentiable "
        "Finite-Volume Multiphysics Solver on Hybrid Unstructured Meshes",
        size_pt=18.0,
        bold=True,
        color=NAVY,
    )

    p_auth = doc.add_paragraph()
    p_auth.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p_auth.paragraph_format.line_spacing = 1.6
    add_rich_runs(p_auth, "Arpan Nishu^{1}  and  Nanda Kishore^{2}\n", size_pt=14.0, bold=True, color=NAVY)
    add_rich_runs(
        p_auth,
        "^{1}Department of Biosciences and Bioengineering, Indian Institute of Technology Guwahati, "
        "Guwahati 781039, Assam, India (n.arpan@iitg.ac.in)\n"
        "^{2}Department of Chemical Engineering, Indian Institute of Technology Guwahati, "
        "Guwahati 781039, Assam, India (nkishore@iitg.ac.in)",
        size_pt=14.0,
        bold=False,
        color=INK,
    )

    doc.add_page_break()

    # ---------------- PAGE 2: ABSTRACT & INDEX TERMS ----------------
    add_heading_para(doc, "Abstract", size_pt=16.0)
    add_body_para(
        doc,
        f"Commercial Computational Fluid Dynamics (CFD) codes often hide polygon topology, non-orthogonal flux "
        f"splitting, and adjoint linear algebra behind closed-source interfaces. Here we develop AnuPravaha-X, a "
        f"dependency-free C++20 cell-centered Finite Volume Method (FVM) and modal Discontinuous Galerkin (DG) "
        f"solver for two-dimensional (2D) triangle-quadrilateral and three-dimensional (3D) wedge-hexahedron "
        f"meshes. The library imports 2D and 3D Gmsh Computer-Aided Design (CAD) grids and executes conforming "
        f"Red-Green Kelly Adaptive Mesh Refinement (AMR) with zero hanging nodes. Pre-inverted Compressed Sparse "
        f"Row (CSR) Weighted Least-Squares (WLSQ) stencils reconstruct linear gradients to 8.75 \u00d7 10^{{\u221215}} error. "
        f"Reverse Cuthill\u2013McKee (RCM) ordering reduces matrix bandwidth by 25.93\u00d7, Chebyshev Algebraic Multigrid "
        f"(AMG) speeds up Preconditioned Conjugate Gradient (PCG) solves by 9.39\u00d7, and Incomplete Lower\u2013Upper "
        f"(ILU(0)) Generalized Minimal Residual (GMRES) cuts skewed transport iterations by 11.74\u00d7. Mixed-precision "
        f"32/64-bit floating-point (FP32/FP64) iterative refinement halves preconditioner memory while reaching "
        f"3.47 \u00d7 10^{{\u221214}} residual. Method of Manufactured Solutions (MMS) tests confirm second-order spatial "
        f"convergence in 2D (p = {float(mms[-1]['order_l2']):.2f}) and 3D (p = 1.94), while modal Legendre "
        f"Runge\u2013Kutta DG (RKDG-P2) reaches third-order accuracy (p = 3.008). Coupled solvers reproduce unsteady "
        f"Pressure-Implicit with Splitting of Operators (PISO) vortex decay within 0.068%, Conjugate Heat Transfer "
        f"(CHT) interface flux to 3.29 \u00d7 10^{{\u221210}}, and Coupled Level-Set and Volume-of-Fluid (CLSVOF) capillary "
        f"jumps within 2.00%. Further modules solve leaky-dielectric Electrohydrodynamics (EHD, "
        f"{100.0 * float(ehd_rows[0]['core_field_rel_err']):.2f}% core error), 21700 Lithium-ion (Li-ion) Phase "
        f"Change Material (PCM) cooling ({float(bat_end['DrySensibleAir']['peak_temp_K']):.2f} K to "
        f"{float(bat_end['HybridPCMLiquid']['peak_temp_K']):.2f} K), P_{{1}} radiation, and Hartmann Magnetohydrodynamics "
        f"(MHD). Immersed Boundary Method (IBM) Autonomous Underwater Vehicle (AUV) optimization cuts drag by 67.53%, "
        f"C++20 Fourier Neural Operators (FNO-2D) run 77.0\u00d7 faster, and Discrete-Adjoint fin optimization reduces "
        f"thermal compliance by 79.20%.",
    )

    add_body_para(
        doc,
        "Adaptive mesh refinement, algebraic multigrid, discontinuous Galerkin, discrete adjoint, "
        "electrohydrodynamics, finite volume method, Fourier neural operator, hybrid unstructured mesh, "
        "magnetohydrodynamics, phase change material, Reverse Cuthill\u2013McKee ordering, Rhie\u2013Chow interpolation.",
        bold_prefix="Index Terms: ",
    )

    # ---------------- SECTION 1 & TABLE 1 (ALL 62 ABBREVIATIONS) ----------------
    add_heading_para(doc, "1. Introduction, Abbreviations, and Governing Formulations")
    add_body_para(
        doc,
        "Hybrid unstructured meshes place triangles or prisms along curved internal walls and quadrilaterals "
        "or hexahedra across bulk boundary layers [1], [2]. Writing and parallelizing coupled multiphysics "
        "solvers on such grids requires direct access to face-area topology, skewness-corrected diffusion fluxes, "
        "Krylov preconditioners, and ghost-cell halo buffers. Table 1 expands every technical abbreviation used "
        "in this manuscript.",
    )

    add_styled_table(
        doc,
        1,
        "Alphabetical list of technical abbreviations and plain-English expansions",
        ["Abbreviation", "Complete Plain-English Expansion"],
        [
            ["AD", "Automatic Differentiation via dual-number operator overloading"],
            ["AMG", "Algebraic Multigrid two-level Galerkin aggregation preconditioner"],
            ["AMR", "Adaptive Mesh Refinement conforming red-green local subdivision"],
            ["ARM64", "64-Bit Advanced Reduced Instruction Set Computer architecture"],
            ["AUV", "Autonomous Underwater Vehicle hydrodynamic hull platform"],
            ["BFS", "Breadth-First Search graph traversal level-set ordering"],
            ["BiCGSTAB", "Biconjugate Gradient Stabilized Krylov subspace linear solver"],
            ["C-ABI", "C Application Binary Interface shared-library interoperability layer"],
            ["CAD", "Computer-Aided Design unstructured Gmsh .msh geometry format"],
            ["CFD", "Computational Fluid Dynamics"],
            ["CHT", "Conjugate Heat Transfer coupled solid\u2013fluid energy transport"],
            ["CLSVOF", "Coupled Level-Set and Volume-of-Fluid two-phase interface method"],
            ["CSF", "Continuum Surface Force capillary surface-tension formulation"],
            ["CSR", "Compressed Sparse Row matrix storage format"],
            ["DG", "Discontinuous Galerkin high-order modal Legendre conservation method"],
            ["EHD", "Electrohydrodynamics (coupled electric field and fluid motion)"],
            ["ESP", "Electrostatic Precipitator industrial flue-gas particulate collector"],
            ["FGMRES-IR", "Flexible Generalized Minimal Residual with Iterative Refinement"],
            ["FMA", "Fused Multiply\u2013Add single-cycle hardware vector instruction"],
            ["FNO-2D", "Two-Dimensional Fourier Neural Operator spectral surrogate"],
            ["FP32", "32-Bit IEEE-754 Single-Precision Floating-Point arithmetic"],
            ["FP64", "64-Bit IEEE-754 Double-Precision Floating-Point arithmetic"],
            ["FVM", "Finite Volume Method"],
            ["GCL", "Geometric Conservation Law (closed control-volume surface area vector sum equals zero)"],
            ["GMRES", "Generalized Minimal Residual non-symmetric Krylov subspace solver"],
            ["GPU", "Graphics Processing Unit hardware compute accelerator"],
            ["HLL", "Harten\u2013Lax\u2013van Leer approximate Riemann shock-capturing flux"],
            ["HPC", "High-Performance Computing"],
            ["IBM", "Immersed Boundary Method Brinkman direct-forcing obstacle solver"],
            ["IIT", "Indian Institute of Technology"],
            ["ILU(0)", "Zero-Fill Incomplete Lower\u2013Upper sparse matrix factorization"],
            ["KAN", "Kolmogorov\u2013Arnold Network spline-basis neural PDE approximator"],
            ["LBM", "Lattice Boltzmann Method mesoscopic kinetic flow solver"],
            ["Li-ion", "Lithium-ion electrochemical cell technology"],
            ["LU", "Lower\u2013Upper triangular matrix factorization"],
            ["MCUPS", "Million Cell-Updates Per Second parallel throughput metric"],
            ["MHD", "Magnetohydrodynamics electrically conducting Lorentz-force fluid flow"],
            ["MMS", "Method of Manufactured Solutions formal verification protocol"],
            ["MPI", "Message Passing Interface distributed-memory standard"],
            ["MUSCL", "Monotone Upstream-Centered Schemes for Conservation Laws"],
            ["NEON", "128-Bit Single-Instruction Multiple-Data vector unit on ARM64"],
            ["OC", "Optimality Criteria volume-constrained bisection update"],
            ["P_{1}", "First-Order Spherical Harmonics participating-media radiation model"],
            ["PCG", "Preconditioned Conjugate Gradient symmetric linear solver"],
            ["PCM", "Phase Change Material for latent-heat thermal buffering"],
            ["PDE", "Partial Differential Equation"],
            ["PISO", "Pressure-Implicit with Splitting of Operators unsteady flow solver"],
            ["RAM", "Random-Access Memory hardware storage footprint"],
            ["RCB", "Recursive Coordinate Bisection graph-free domain partitioning"],
            ["RCM", "Reverse Cuthill\u2013McKee sparse matrix bandwidth reduction ordering"],
            ["RKDG-P2", "Third-Order Modal Legendre Runge\u2013Kutta Discontinuous Galerkin solver"],
            ["RMSE", "Root-Mean-Square Error against reference benchmark profiles"],
            ["SciML", "Scientific Machine Learning"],
            ["SIMD", "Single-Instruction Multiple-Data hardware vector parallelism"],
            ["SIMP", "Solid Isotropic Material with Penalization topology optimization"],
            ["SIMPLE", "Semi-Implicit Method for Pressure-Linked Equations"],
            ["SINDy", "Sparse Identification of Nonlinear Dynamics governing-equation discovery"],
            ["SLURM", "Simple Linux Utility for Resource Management cluster scheduler"],
            ["SpMV", "Sparse Matrix\u2013Vector multiplication kernel"],
            ["SSP-RK3", "Three-Stage Strong-Stability-Preserving Runge\u2013Kutta integrator"],
            ["VOF", "Volume of Fluid diffuse/sharp interface indicator field"],
            ["VRFB", "Vanadium Redox Flow Battery porous electrochemical cell"],
            ["VTK", "Visualization Toolkit unstructured grid file format"],
            ["WLSQ", "Weighted Least-Squares cell-centered gradient reconstruction"],
        ],
    )

    add_formula_band(
        doc,
        "S_{f} = E_{f} + T_{f},   E_{f} = [(S_{f} \u00b7 S_{f}) / (d_{PN} \u00b7 S_{f})] d_{PN},   (grad \u03c6)_{f} \u00b7 S_{f} = (||E_{f}|| / ||d_{PN}||)(\u03c6_{N} \u2212 \u03c6_{P}) + (grad \u03c6)_{f} \u00b7 T_{f}",
        "where S_{f} denotes the outward face area vector (m), E_{f} denotes Jasak's [8] over-relaxed orthogonal "
        "vector aligned with centroid vector d_{PN} = x_{N} \u2212 x_{P} (m), and T_{f} = S_{f} \u2212 E_{f} denotes the deferred "
        "cross-diffusion skewness vector. For S_{f} = (0.020, 0.005) m and d_{PN} = (0.020, 0.000) m, "
        "E_{f} = (0.02125, 0.000) m and T_{f} = (\u22120.00125, 0.005) m [1], [8].",
    )

    add_formula_band(
        doc,
        "(\u2202R / \u2202T)^{T} \u03bb = \u2212(\u2202J / \u2202T)^{T},   dJ / d\u03b3_{k} = \u2202J / \u2202\u03b3_{k} + \u03bb^{T} (\u2202R / \u2202\u03b3_{k})",
        "where R(T, \u03b3) = 0 denotes the discrete unstructured FVM residual vector across N_{c} control volumes, "
        "J(T, \u03b3) denotes the scalar thermal compliance objective, and \u03bb denotes the discrete adjoint vector "
        "[27]. Across 384 skewed hybrid cells at \u03b3 = 0.25, summing dJ/d\u03b3_{k} gives "
        "\u22121.054595, matching forward-mode Dual<double> AD within 3.48 \u00d7 10^{\u221213} relative error.",
    )

    # ---------------- SECTION 2: FIGURES 1-8 & TABLES 2-5 ----------------
    add_heading_para(doc, "2. Verification Benchmarks, Multiphysics Validation, and Parallel Scaling")
    add_body_para(
        doc,
        "Figures 1 through 8 and Tables 2 through 5 report quantitative verification across 2D and 3D skewed hybrid "
        "meshes, Ghia et al. [13] lid-driven cavity profiles, and De and Dalal [3] heated square-cylinder "
        "natural convection. Subsequent tests cover Taylor [5] leaky-dielectric EHD circulation, Brent et al. "
        "[7] 21700 Li-ion battery PCM cooling, Chebyshev-AMG and ILU(0)-GMRES preconditioning, two-stage PISO, "
        "harmonic CHT, and balanced-force CLSVOF. Final benchmarks verify Micro-AUV IBM drag reduction, Kelly AMR, "
        "modal RKDG-P2, P_{1} radiation, Hartmann MHD, mixed-precision FP32/FP64 Krylov refinement, C++20 spectral "
        "FNO-2D, and Discrete-Adjoint fin optimization.",
    )

    add_figure_block(
        doc,
        1,
        "fig1_mms_hybrid_convergence.png",
        "Skewed hybrid unstructured mesh decomposition and Method of Manufactured Solutions spatial convergence.",
        "Panel (a) shows the mixed triangle-quadrilateral topology and over-relaxed vector split S_{f} = E_{f} + T_{f}. "
        "Panel (b) confirms second-order convergence (p = 1.97, 318.1\u00d7 lower L_{2} error than uncorrected FVM across "
        "216 to 13,824 cells).",
    )

    add_figure_block(
        doc,
        2,
        "fig2_ghia_and_de_dalal_benchmarks.png",
        "Validation of collocated Rhie\u2013Chow SIMPLE against Ghia cavity profiles and De\u2013Dalal square-cylinder convection.",
        "Panel (a) matches unstructured centerline u(0.5, y) profiles at Re = 100 (RMSE 0.0062) and Re = 400 "
        "(RMSE 0.0196) against Ghia et al. [13]. Panel (b) shows cylinder Nusselt numbers rising from 4.80 "
        "(Ra = 10^{3}) to 8.77 (Ra = 10^{5}) with 0.116% global heat-flux closure [3].",
    )

    add_styled_table(
        doc,
        2,
        "Summary of coupled 2D/3D multiphysics, Krylov, PISO, CHT, CLSVOF, AUV-IBM, AMR, RKDG-P2, MHD, P_{1}, and adjoint benchmarks",
        ["Module / Benchmark", "Primary Reference", "Computed Benchmark Metric", "Residual / Memory Bound"],
        [
            ["2D & 3D Hybrid MMS + Gmsh CAD", "Jasak [8]; Roache [12]", "2D p = 1.97 (318\u00d7); 3D p = 1.94 (Gmsh .msh)", "3D GCL = 7.49 \u00d7 10^{\u221218}"],
            ["2D Ghia, 3D Ku & De\u2013Dalal", "Ghia [13]; Ku [15]; De & Dalal [3]", "2D RMSE 0.0062; 3D Ku RMSE 0.059; Nu 4.80\u20138.77", "0.116% heat-flux balance"],
            ["ILU(0)-GMRES(25) High-P\u00e9clet", "Saad & Schultz [20]", "1,176 skewed cells: 317 to 27 iterations (11.74\u00d7)", "Relative residual < 10^{\u221210}"],
            ["Two-Stage Unsteady PISO Vortex", "Issa [23]", "Taylor\u2013Green kinetic-energy error = 0.068%", "Max div = 1.75 \u00d7 10^{\u221215}"],
            ["Monolithic Harmonic CHT", "Patankar [22]", "Interface T = 390.82 K (exact 390.91 K)", "Flux balance 3.29 \u00d7 10^{\u221210}"],
            ["CLSVOF & Micro-AUV IBM", "Brackbill [24]; Mittal [28]", "Young\u2013Laplace 2.00% error; AUV drag \u221267.53%", "Mass drift 2.82 \u00d7 10^{\u221216}"],
            ["Cheb-AMG, FNO-2D & Fin Adjoint", "Adams [19]; Li [29]; Bendsoe [30]", "Cheb-AMG 9.39\u00d7; FNO-2D 77.0\u00d7; Fin \u221279.20% J", "Zero inner dot products"],
            ["Kelly AMR, P_{1} Radiation & MHD", "Kelly [16]; Modest [26]; Hartmann [25]", "AMR 2.32\u00d7; P_{1} Nu 3.27\u00d7; MHD Ha = 8 err 0.352%", "GCL = 0; 0 hanging nodes"],
            ["Modal RKDG-P2 & Mixed FP32/64", "Cockburn & Shu [17]; Carson & Higham [21]", "RKDG-P2 order 3.01 (9,337\u00d7); residual 3.47 \u00d7 10^{\u221214}", "50% preconditioner RAM cut"],
            ["Taylor EHD & 21700 Battery PCM", "Taylor [5]; Brent et al. [7]", "3.10% core field error; 313.08 K to 303.88 K", "9.20 K peak clamping"],
            ["Galerkin AMG-PCG & Adjoint AD", "Adams [19]; Giles & Pierce [27]", "Galerkin AMG 206 to 27 iterations (7.63\u00d7)", "3.48 \u00d7 10^{\u221213} AD parity"],
            ["RCM + ARM64 NEON / Metal SIMD", "George & Liu [18]", "25.93\u00d7 CSR bandwidth cut; 1,228.0 MCUPS", "1.33 \u00d7 10^{\u221215} FP64 parity"],
            ["100-Package Open-Source Suite", "Manik, Dalal & Natarajan [1]", "Flagship C++20 engine + 99 companion solvers", "33 C++20 & 99 CSV tests"],
        ],
    )

    add_figure_block(
        doc,
        3,
        "fig3_ehd_and_battery_pcm_multiphysics.png",
        "Leaky-dielectric EHD droplet deformation and transient 21700 Li-ion battery enthalpy-porosity PCM cooling.",
        "Panel (a) validates prolate (R = 5, S = 2) and oblate (R = 0.2, S = 2) deformation slopes against Taylor [5]. "
        "Panel (b) tracks 360 s 3C surge peak cell temperature across dry air, pure paraffin PCM, and finned PCM "
        "with liquid microchannel cooling.",
    )

    add_styled_table(
        doc,
        3,
        f"Multi-core C++20 lock-free strong-scaling benchmark across {int(sc_rows[0]['num_cells']):,} skewed hybrid cells",
        ["Threads P", "RCB Cut Faces", "Wall Time (ms)", "Speedup S(P)", "Efficiency (%)", "Throughput (MCUPS)"],
        [
            [
                r["threads"],
                r["edge_cuts"],
                f"{float(r['wall_ms']):.1f}",
                f"{float(r['speedup']):.2f}\u00d7",
                f"{float(r['efficiency_pct']):.1f}%",
                f"{float(r['mcu_per_sec']):.1f}",
            ]
            for r in sc_rows
        ],
    )

    add_figure_block(
        doc,
        4,
        "fig4_parallel_scaling_and_architecture.png",
        "Multi-core C++20 strong-scaling speedup and four-way RCB ghost-cell halo-exchange solver architecture.",
        "Panel (a) reports multi-core speedup S(P) and MCUPS throughput from 1 to 8 threads. Panel (b) depicts "
        "four-way Recursive Coordinate Bisection (RCB) partitioning and bidirectional ghost-cell halo synchronization.",
    )

    add_figure_block(
        doc,
        5,
        "fig5_v6_gmres_piso_cht_3d_benchmarks.png",
        "Verification of right-preconditioned ILU(0)-GMRES(25) high-P\u00e9clet convergence (11.74\u00d7 speedup) and two-stage unsteady PISO Taylor\u2013Green vortex decay (0.068% error).",
        "Panel (a) shows ILU(0)-GMRES(25) reaching 10^{\u221210} in 27 iterations versus 317 iterations for Jacobi-GMRES(25) across 1,176 skewed hybrid cells. Panel (b) shows two-stage unsteady PISO kinetic-energy markers matching analytical viscous decay 0.25 exp(\u22124\u03c0^{2}\u03bdt) within 0.068%.",
    )

    add_figure_block(
        doc,
        6,
        "fig6_v7_clsvof_auv_ibm_adjoint_topopt.png",
        "Verification of balanced-force CLSVOF Young\u2013Laplace capillary jump (\u0394p = \u03c3/R) and closed-loop Discrete-Adjoint thermal fin topology optimization (\u221279.2% compliance).",
        "Panel (a) matches skewed-grid CLSVOF droplet capillary jumps across R = 0.16 to 0.35 m against analytical \u03c3/R within 2.00% at 2.82 \u00d7 10^{\u221216} mass drift. Panel (b) lowers thermal compliance by 79.20% over 18 Discrete-Adjoint optimality-criteria iterations at 40% copper volume fraction.",
    )

    add_figure_block(
        doc,
        7,
        "fig7_v8_mhd_hartmann_and_dg_p2_amr.png",
        "Verification of MHD liquid-metal Hartmann Lorentz velocity profiles (Ha = 0, 4, 8) and third-order modal Legendre RKDG-P2 spatial convergence (p = 3.008).",
        "Panel (a) matches unstructured hybrid FVM normalized velocity profiles against analytical hyperbolic Hartmann solutions within 0.352% across Ha = 0, 4, 8. Panel (b) confirms third-order spatial convergence (p = 3.008, 9,336.6\u00d7 lower error than first-order FVM).",
    )

    add_figure_block(
        doc,
        8,
        "fig8_exascale_architecture_3d_cad_amr_pipeline.png",
        "Three-dimensional conforming wedge-hexahedron CAD topology, Red-Green Kelly AMR closure, and five-stage AnuPravaha-X C++20 multiphysics and adjoint pipeline.",
        "Panel (a) depicts the extruded 3D conforming hybrid CAD mesh combining hexahedra (teal) and wedges (blue, p = 1.94) alongside 2D Red-Green Kelly AMR closure (0 hanging nodes, 2.32\u00d7 lower error). Panel (b) maps the five-stage C++20 pipeline from Gmsh CAD and RCM through WLSQ/DG, Krylov/SIMD, and coupled multiphysics to Discrete-Adjoint optimization and C++20 FNO-2D surrogates.",
    )

    add_styled_table(
        doc,
        4,
        "Method of Manufactured Solutions spatial convergence across skewed hybrid triangle-quadrilateral grids",
        ["Cells (Tri / Quad)", "Scale h (m)", "Uncorrected L_{2}", "Corrected L_{2}", "Observed Order p"],
        [
            [
                f"{rc['num_cells']} ({rc['num_tri']} / {rc['num_quad']})",
                f"{float(rc['h']):.4f}",
                fmt_sci_rich(float(ru["l2_error"])),
                fmt_sci_rich(float(rc["l2_error"])),
                "--" if float(rc["order_l2"]) == 0.0 else f"{float(rc['order_l2']):.2f}",
            ]
            for rc, ru in zip(mms, mms_u)
        ],
    )

    add_styled_table(
        doc,
        5,
        "Domain distribution across the 100-package AnuPravaha-X open-source CFD, parallel linear-algebra, and SciML suite",
        ["Package Group", "Representative Solver Modules", "Automated Test Coverage"],
        [
            ["Core C++20 Engine (#00)", "anupravaha-x-parallel-multiphysics-fvm (2D/3D C++20 + C-ABI + Metal/NEON)", "33 C++20 unit tests & Python C-ABI"],
            ["Unstructured & Krylov (#01\u2013#19)", "RCB Mesh, Krylov/AMG, SIMPLE/PISO, CLSVOF, EHD, PCM, VRFB, LBM, P_{1}, MHD, FNO-2D, Adjoint, RCM", "19 standalone benchmark suites"],
            ["3D CAD, IBM & High-Order (#20\u2013#49)", "3D Wedge+Hex, IBM, Micro-AUV, ESP Duct, Hydro-Turbine, Metal-Hydride, DG-P2, SEM, PINN, GNN, AMR", "30 standalone benchmark suites"],
            ["Phase-Change, Euler & SciML (#50\u2013#99)", "Cavitation, Boiling, PLIC-VOF, EWOD, PEMFC, SOFC, WENO5, ALE-FSI, DeepONet, KAN, SINDy, Schwarz", "50 standalone benchmark suites"],
        ],
    )

    # ---------------- SECTION 3: COMPLETE 31-ENTRY REFERENCES ----------------
    add_heading_para(doc, "3. References")
    refs = [
        "[1] J. Manik, M. Parmananda, S. Kotoky, P. Borgohain, A. Dalal, and G. Natarajan, \"Lessons from Anupravaha: Towards a general purpose computational framework on hybrid unstructured meshes for multi-physics applications,\" in Proc. ICHMT Int. Symp. Advances in Computational Heat Transfer (CHT-17), Napoli, Italy, 2017, Paper CHT-17-209.",
        "[2] A. Dalal, V. Eswaran, and G. Biswas, \"A finite-volume method for Navier\u2013Stokes equations on unstructured meshes,\" Numer. Heat Transf. B, vol. 53, no. 3, pp. 238\u2013259, 2008.",
        "[3] A. K. De and A. Dalal, \"A numerical study of natural convection around a square, horizontal, heated cylinder placed in an enclosure,\" Int. J. Heat Mass Transf., vol. 49, no. 23\u201324, pp. 4608\u20134623, 2006.",
        "[4] A. Dalal and M. K. Das, \"Laminar natural convection in an enclosure with a wavy wall heated from below,\" Int. J. Heat Mass Transf., vol. 48, no. 11, pp. 2151\u20132166, 2005.",
        "[5] G. I. Taylor, \"Studies in electrohydrodynamics. I. The circulation produced in a drop by an electric field,\" Proc. R. Soc. Lond. A, vol. 291, no. 1425, pp. 159\u2013166, 1966.",
        "[6] D. A. Saville, \"Electrohydrodynamics: The Taylor\u2013Melcher leaky dielectric model,\" Annu. Rev. Fluid Mech., vol. 29, pp. 27\u201364, 1997.",
        "[7] A. D. Brent, V. R. Voller, and K. J. Reid, \"Enthalpy-porosity technique for modeling convection-diffusion phase change: Application to the melting of a pure metal,\" Numer. Heat Transf., vol. 13, no. 3, pp. 297\u2013318, 1988.",
        "[8] H. Jasak, \"Error analysis and estimation for the finite volume method with applications to fluid flows,\" Ph.D. dissertation, Imperial College, London, UK, 1996.",
        "[9] C. M. Rhie and W. L. Chow, \"Numerical study of the turbulent flow past an airfoil with trailing edge separation,\" AIAA J., vol. 21, no. 11, pp. 1525\u20131532, 1983.",
        "[10] S. Majumdar, \"Role of underrelaxation in momentum interpolation for calculation of flow with nonstaggered grids,\" Numer. Heat Transf., vol. 13, no. 1, pp. 125\u2013132, 1988.",
        "[11] H. A. van der Vorst, \"Bi-CGSTAB: A fast and smoothly converging variant of Bi-CG for the solution of nonsymmetric linear systems,\" SIAM J. Sci. Stat. Comput., vol. 13, no. 2, pp. 631\u2013644, 1992.",
        "[12] P. J. Roache, \"Code verification by the method of manufactured solutions,\" J. Fluids Eng., vol. 124, no. 1, pp. 4\u201310, 2002.",
        "[13] U. Ghia, K. N. Ghia, and C. T. Shin, \"High-Re solutions for incompressible flow using the Navier\u2013Stokes equations and a multigrid method,\" J. Comput. Phys., vol. 48, no. 3, pp. 387\u2013411, 1982.",
        "[14] J. W. Strutt (Lord Rayleigh), \"On the influence of obstacles arranged in rectangular order upon the properties of a medium,\" Philos. Mag. Ser. 5, vol. 34, no. 211, pp. 481\u2013502, 1892.",
        "[15] H. C. Ku, R. S. Hirsh, and T. D. Taylor, \"A pseudospectral matrix element method for solution of three-dimensional incompressible flows and its parallel implementation,\" J. Comput. Phys., vol. 70, no. 2, pp. 439\u2013462, 1987.",
        "[16] D. W. Kelly, J. P. De S. R. Gago, O. C. Zienkiewicz, and I. Babuska, \"A posteriori error analysis and adaptive processes in the finite element method: Part I: Error analysis,\" Int. J. Numer. Methods Eng., vol. 19, no. 11, pp. 1593\u20131619, 1983.",
        "[17] B. Cockburn and C.-W. Shu, \"TVB Runge\u2013Kutta local projection discontinuous Galerkin finite element method for conservation laws II: General framework,\" Math. Comput., vol. 52, no. 186, pp. 411\u2013435, 1989.",
        "[18] A. George and J. W. H. Liu, Computer Solution of Large Sparse Positive Definite Systems. Englewood Cliffs, NJ: Prentice-Hall, 1981.",
        "[19] M. Adams, M. Brezina, J. Hu, and R. Tuminaro, \"Parallel multigrid smoothing: Polynomial versus Gauss\u2013Seidel,\" J. Comput. Phys., vol. 188, no. 2, pp. 593\u2013610, 2003.",
        "[20] Y. Saad and M. H. Schultz, \"GMRES: A generalized minimal residual algorithm for solving nonsymmetric linear systems,\" SIAM J. Sci. Stat. Comput., vol. 7, no. 3, pp. 856\u2013869, 1986.",
        "[21] E. Carson and N. J. Higham, \"Accelerating the solution of linear systems by iterative refinement in three precisions,\" SIAM J. Sci. Comput., vol. 40, no. 2, pp. A817\u2013A847, 2018.",
        "[22] S. V. Patankar, Numerical Heat Transfer and Fluid Flow. Washington, DC: Hemisphere, 1980.",
        "[23] R. I. Issa, \"Solution of the implicitly discretised fluid flow equations by operator-splitting,\" J. Comput. Phys., vol. 62, no. 1, pp. 40\u201365, 1986.",
        "[24] J. U. Brackbill, D. B. Kothe, and C. Zemach, \"A continuum method for modeling surface tension,\" J. Comput. Phys., vol. 100, no. 2, pp. 335\u2013354, 1992.",
        "[25] J. Hartmann, \"Hg-Dynamics I: Theory of the laminar flow of an electrically conductive liquid in a homogeneous magnetic field,\" Kgl. Danske Vidensk. Selsk. Mat.-Fys. Medd., vol. 15, no. 6, pp. 1\u201328, 1937.",
        "[26] M. F. Modest, Radiative Heat Transfer, 3rd ed. New York: Academic Press, 2013.",
        "[27] M. B. Giles and N. A. Pierce, \"An introduction to the adjoint approach to design,\" Flow Turbul. Combust., vol. 65, no. 3\u20134, pp. 393\u2013415, 2000.",
        "[28] R. Mittal and G. Iaccarino, \"Immersed boundary methods,\" Annu. Rev. Fluid Mech., vol. 37, pp. 239\u2013261, 2005.",
        "[29] Z. Li, N. Kovachki, K. Azizzadenesheli, B. Liu, K. Bhattacharya, A. Stuart, and A. Anandkumar, \"Fourier neural operator for parametric partial differential equations,\" in Proc. Int. Conf. Learn. Represent. (ICLR), 2021.",
        "[30] M. P. Bends\u00f8e and O. Sigmund, Topology Optimization: Theory, Methods, and Applications. Berlin: Springer, 2003.",
        "[31] V. Venkatakrishnan, \"Convergence to steady state solutions of the Euler equations on unstructured grids with limiters,\" J. Comput. Phys., vol. 118, no. 1, pp. 120\u2013130, 1995.",
    ]
    for ref_line in refs:
        add_body_para(doc, ref_line, align=WD_ALIGN_PARAGRAPH.LEFT, space_after=4, line_spacing=1.5)

    os.makedirs(REPORT_DIR, exist_ok=True)
    report_docx = os.path.join(REPORT_DIR, "AnuPravaha_X_IEEEtran.docx")
    root_docx = os.path.join(ROOT, "AnuPravaha_X_IEEEtran.docx")
    doc.save(report_docx)
    scrub_pure_black_from_docx_xml(report_docx)
    shutil.copy2(report_docx, root_docx)

    print("[OK] Built and MD5-synced 14.0 pt AnuPravaha_X_IEEEtran.docx!")


if __name__ == "__main__":
    main()
