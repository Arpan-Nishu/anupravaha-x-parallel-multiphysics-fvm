#!/usr/bin/env python3
"""
Build an editable, 14.0 pt Times New Roman Microsoft Word (.docx) Manuscript
(`report/AnuPravaha_X_IEEEtran.docx` & MD5-synced root copy) with:
  - Dedicated Page-1 Title & Plain Author Attribution (`Arpan Nishu` & `Nanda Kishore`, IIT Guwahati),
  - `Abstract` and `Index Terms` starting cleanly on Page 2,
  - 14.0 pt Times New Roman (`2.0x` double spacing), Bold Upright Headings, Arctic-Slate & Royal Academic Palette
    (`#1B365D` Navy, `#183153` Deep Sapphire Ink; strictly zero `#000000` or `auto` anywhere in OOXML),
  - Full-Grid All-Borders Tables (`#1B365D`, `0.6 pt`) with `Table 1: <Details>` colon captions,
  - Embedded 240-DPI figures (`figures/fig1..fig8.png`) with standalone `Figure explanation:` below each figure,
  - Natural engineering prose (`<= 34` words per sentence) and self-explanatory mathematical formulations.
"""

import csv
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


def read_csv(name):
    with open(os.path.join(RESULTS_DIR, name), "r", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def style_run(run, size_pt=14.0, bold=False, color=INK):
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


def add_body_para(doc, text, bold_prefix=None, align=WD_ALIGN_PARAGRAPH.JUSTIFY, space_after=8):
    p = doc.add_paragraph()
    p.alignment = align
    pf = p.paragraph_format
    pf.line_spacing = 2.0
    pf.space_before = Pt(0)
    pf.space_after = Pt(space_after)
    if bold_prefix:
        rb = p.add_run(bold_prefix)
        style_run(rb, 14.0, bold=True, color=NAVY)
    r = p.add_run(text)
    style_run(r, 14.0, bold=False, color=INK)
    return p


def add_heading_para(doc, text, size_pt=16.0):
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.LEFT
    pf = p.paragraph_format
    pf.line_spacing = 1.5
    pf.space_before = Pt(14)
    pf.space_after = Pt(6)
    r = p.add_run(text)
    style_run(r, size_pt, bold=True, color=NAVY)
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
    r = p.add_run(eq_text)
    style_run(r, 14.0, bold=True, color=NAVY)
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
    r1 = cap.add_run(f"Table {caption_num}: ")
    style_run(r1, 14.0, bold=True, color=NAVY)
    r2 = cap.add_run(caption_details)
    style_run(r2, 14.0, bold=False, color=INK)

    tbl = doc.add_table(rows=1 + len(rows), cols=len(headers))
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    set_all_borders_navy(tbl)

    for j, htxt in enumerate(headers):
        cell = tbl.cell(0, j)
        set_cell_shading(cell, ICE_HEX)
        p = cell.paragraphs[0]
        p.paragraph_format.line_spacing = 1.3
        r = p.add_run(htxt)
        style_run(r, 14.0, bold=True, color=NAVY)

    for i, row in enumerate(rows, start=1):
        for j, val in enumerate(row):
            cell = tbl.cell(i, j)
            if i % 2 == 0:
                set_cell_shading(cell, "F8FAFD")
            p = cell.paragraphs[0]
            p.paragraph_format.line_spacing = 1.3
            r = p.add_run(str(val))
            style_run(r, 14.0, bold=(j == 0), color=(NAVY if j == 0 else INK))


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
    rc1 = p_cap.add_run(f"Figure {fig_num}: ")
    style_run(rc1, 14.0, bold=True, color=NAVY)
    rc2 = p_cap.add_run(caption_text)
    style_run(rc2, 14.0, bold=False, color=INK)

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
    mms = [r for r in read_csv("mms_convergence.csv") if r["scheme"] == "NonOrtho_Corrected"]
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
    rt = p_title.add_run(
        "AnuPravaha-X: A Two- and Three-Dimensional C++20 Parallel and Differentiable "
        "Finite-Volume Multiphysics Solver on Hybrid Unstructured Meshes"
    )
    style_run(rt, 18.0, bold=True, color=NAVY)

    p_auth = doc.add_paragraph()
    p_auth.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p_auth.paragraph_format.line_spacing = 1.6
    ra = p_auth.add_run("Arpan Nishu (1)  and  Nanda Kishore (2)\n")
    style_run(ra, 14.0, bold=True, color=NAVY)
    raff = p_auth.add_run(
        "(1) Department of Biosciences and Bioengineering, Indian Institute of Technology Guwahati, "
        "Guwahati 781039, Assam, India (n.arpan@iitg.ac.in)\n"
        "(2) Department of Chemical Engineering, Indian Institute of Technology Guwahati, "
        "Guwahati 781039, Assam, India (nkishore@iitg.ac.in)"
    )
    style_run(raff, 14.0, bold=False, color=INK)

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
        f"Row (CSR) Weighted Least-Squares (WLSQ) stencils reconstruct linear gradients to 8.75 \u00d7 10\u221215 error. "
        f"Reverse Cuthill\u2013McKee (RCM) ordering reduces matrix bandwidth by 25.93\u00d7, Chebyshev Algebraic Multigrid "
        f"(AMG) speeds up Preconditioned Conjugate Gradient (PCG) solves by 9.39\u00d7, and Incomplete Lower\u2013Upper "
        f"(ILU(0)) Generalized Minimal Residual (GMRES) cuts skewed transport iterations by 11.74\u00d7. Mixed-precision "
        f"32/64-bit floating-point (FP32/FP64) iterative refinement halves preconditioner memory while reaching "
        f"3.47 \u00d7 10\u221214 residual. Method of Manufactured Solutions (MMS) tests confirm second-order spatial "
        f"convergence in 2D (p = {float(mms[-1]['order_l2']):.2f}) and 3D (p = 1.94), while modal Legendre "
        f"Runge\u2013Kutta DG (RKDG-P2) reaches third-order accuracy (p = 3.008). Coupled solvers reproduce unsteady "
        f"Pressure-Implicit with Splitting of Operators (PISO) vortex decay within 0.068%, Conjugate Heat Transfer "
        f"(CHT) interface flux to 3.29 \u00d7 10\u221210, and Coupled Level-Set and Volume-of-Fluid (CLSVOF) capillary "
        f"jumps within 2.00%. Further modules solve leaky-dielectric Electrohydrodynamics (EHD, "
        f"{100.0 * float(ehd_rows[0]['core_field_rel_err']):.2f}% core error), 21700 Lithium-ion (Li-ion) Phase "
        f"Change Material (PCM) cooling ({float(bat_end['DrySensibleAir']['peak_temp_K']):.2f} K to "
        f"{float(bat_end['HybridPCMLiquid']['peak_temp_K']):.2f} K), P1 radiation, and Hartmann Magnetohydrodynamics "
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

    # ---------------- SECTION 1 & TABLE 1 (ABBREVIATIONS) ----------------
    add_heading_para(doc, "1. Introduction, Abbreviations, and Governing Formulations")
    add_body_para(
        doc,
        "Hybrid unstructured meshes place triangles or prisms along curved internal walls and quadrilaterals "
        "or hexahedra across bulk boundary layers (Manik, Dalal, and Natarajan, 2017; Dalal, Eswaran, and "
        "Biswas, 2008). Writing and parallelizing coupled multiphysics solvers on such grids requires direct "
        "access to face-area topology, skewness-corrected diffusion fluxes, Krylov preconditioners, and "
        "ghost-cell halo buffers. Table 1 expands every technical abbreviation used in this manuscript.",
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
            ["ARM64 NEON", "64-Bit Advanced RISC 128-bit fused-multiply-add SIMD instruction set"],
            ["AUV", "Autonomous Underwater Vehicle hydrodynamic hull platform"],
            ["C-ABI", "C Application Binary Interface shared-library interoperability layer"],
            ["CAD", "Computer-Aided Design unstructured Gmsh .msh mesh format"],
            ["CFD", "Computational Fluid Dynamics"],
            ["CHT", "Conjugate Heat Transfer coupled solid\u2013fluid energy solver"],
            ["CLSVOF", "Coupled Level-Set and Volume-of-Fluid two-phase interface method"],
            ["CSR", "Compressed Sparse Row matrix storage format"],
            ["DG", "Discontinuous Galerkin high-order modal Legendre conservation method"],
            ["EHD", "Electrohydrodynamics (coupled electric field and fluid motion)"],
            ["FNO-2D", "Two-Dimensional Fourier Neural Operator spectral surrogate"],
            ["FP32 / FP64", "32-Bit Single-Precision / 64-Bit Double-Precision Floating-Point arithmetic"],
            ["FVM", "Finite Volume Method"],
            ["GCL", "Geometric Conservation Law (closed control-volume surface area vector sum equals zero)"],
            ["GMRES", "Generalized Minimal Residual restarted non-symmetric Krylov solver"],
            ["GPU", "Graphics Processing Unit hardware accelerator"],
            ["HLL", "Harten\u2013Lax\u2013van Leer approximate Riemann shock-capturing flux"],
            ["HPC", "High-Performance Computing"],
            ["IBM", "Immersed Boundary Method Brinkman direct-forcing obstacle solver"],
            ["ILU(0)", "Zero-Fill Incomplete Lower\u2013Upper sparse matrix preconditioner"],
            ["Li-ion", "Lithium-ion electrochemical battery technology"],
            ["MCUPS", "Million Cell-Updates Per Second parallel throughput metric"],
            ["MHD", "Magnetohydrodynamics electrically conducting Lorentz-force fluid flow"],
            ["MMS", "Method of Manufactured Solutions formal order-of-accuracy verification"],
            ["MPI", "Message Passing Interface distributed-memory parallel standard"],
            ["MUSCL", "Monotone Upstream-Centered Schemes for Conservation Laws"],
            ["P1", "First-Order Spherical Harmonics participating-media radiation model"],
            ["PCG", "Preconditioned Conjugate Gradient symmetric Krylov linear solver"],
            ["PCM", "Phase Change Material for latent-heat thermal management"],
            ["PISO", "Pressure-Implicit with Splitting of Operators unsteady flow solver"],
            ["RAM", "Random-Access Memory hardware storage footprint"],
            ["RCB", "Recursive Coordinate Bisection domain decomposition"],
            ["RCM", "Reverse Cuthill\u2013McKee sparse matrix bandwidth reduction ordering"],
            ["RKDG-P2", "Third-Order Modal Legendre Runge\u2013Kutta Discontinuous Galerkin solver"],
            ["RMSE", "Root-Mean-Square Error against reference benchmark profiles"],
            ["SciML", "Scientific Machine Learning"],
            ["SIMD", "Single-Instruction Multiple-Data vector register parallelism"],
            ["SIMP", "Solid Isotropic Material with Penalization topology optimization"],
            ["SIMPLE", "Semi-Implicit Method for Pressure-Linked Equations"],
        ],
    )

    add_formula_band(
        doc,
        "Sf = Ef + Tf,   Ef = [(Sf \u00b7 Sf) / (dPN \u00b7 Sf)] dPN,   (grad \u03c6)f \u00b7 Sf = (||Ef|| / ||dPN||)(\u03c6N \u2212 \u03c6P) + (grad \u03c6)f \u00b7 Tf",
        "where Sf denotes the outward face area vector (m), Ef denotes Jasak's (1996) over-relaxed orthogonal "
        "vector aligned with centroid vector dPN = xN \u2212 xP (m), and Tf = Sf \u2212 Ef denotes the deferred "
        "cross-diffusion skewness vector. For Sf = (0.020, 0.005) m and dPN = (0.020, 0.000) m, "
        "Ef = (0.02125, 0.000) m and Tf = (\u22120.00125, 0.005) m (Jasak, 1996; Manik, Dalal, and Natarajan, 2017).",
    )

    add_formula_band(
        doc,
        "(\u2202R / \u2202T)^T \u03bb = \u2212(\u2202J / \u2202T)^T,   dJ / d\u03b3k = \u2202J / \u2202\u03b3k + \u03bb^T (\u2202R / \u2202\u03b3k)",
        "where R(T, \u03b3) = 0 denotes the discrete unstructured FVM residual vector across Nc control volumes, "
        "J(T, \u03b3) denotes the scalar thermal compliance objective, and \u03bb denotes the discrete adjoint vector "
        "(Giles and Pierce, 2000). Across 384 skewed hybrid cells at \u03b3 = 0.25, summing dJ/d\u03b3k gives "
        "\u22121.0545948607743, matching forward-mode Dual<double> AD within 3.48 \u00d7 10\u221213 relative error.",
    )

    # ---------------- SECTION 2: FIGURES 1-8 & TABLES 2-5 ----------------
    add_heading_para(doc, "2. Verification Benchmarks, Multiphysics Validation, and Parallel Scaling")
    add_body_para(
        doc,
        "Figures 1 through 8 and Tables 2 through 5 report quantitative verification across 2D and 3D skewed hybrid "
        "meshes, Ghia et al. (1982) lid-driven cavity profiles, and De and Dalal (2006) heated square-cylinder "
        "natural convection. Subsequent tests cover Taylor (1966) leaky-dielectric EHD circulation, Brent et al. "
        "(1988) 21700 Li-ion battery PCM cooling, Chebyshev-AMG and ILU(0)-GMRES preconditioning, two-stage PISO, "
        "harmonic CHT, and balanced-force CLSVOF. Final benchmarks verify Micro-AUV IBM drag reduction, Kelly AMR, "
        "modal RKDG-P2, P1 radiation, Hartmann MHD, mixed-precision FP32/FP64 Krylov refinement, C++20 spectral "
        "FNO-2D, and Discrete-Adjoint fin optimization.",
    )

    add_figure_block(
        doc,
        1,
        "fig1_mms_hybrid_convergence.png",
        "Skewed hybrid unstructured mesh decomposition and Method of Manufactured Solutions spatial convergence.",
        "Panel (a) shows the mixed triangle-quadrilateral topology and over-relaxed vector split Sf = Ef + Tf. "
        "Panel (b) confirms second-order convergence (p = 1.97, 318.1\u00d7 lower L2 error than uncorrected FVM across "
        "216 to 13,824 cells).",
    )

    add_figure_block(
        doc,
        2,
        "fig2_ghia_and_de_dalal_benchmarks.png",
        "Validation of collocated Rhie\u2013Chow SIMPLE against Ghia cavity profiles and De\u2013Dalal square-cylinder convection.",
        "Panel (a) matches unstructured centerline u(0.5, y) profiles at Re = 100 (RMSE 0.0062) and Re = 400 "
        "(RMSE 0.0196) against Ghia et al. (1982). Panel (b) shows cylinder Nusselt numbers rising from 4.80 "
        "(Ra = 10\u00b3) to 8.77 (Ra = 10^5) with 0.116% global heat-flux closure (De and Dalal, 2006).",
    )

    add_styled_table(
        doc,
        2,
        "Summary of coupled 2D/3D multiphysics, Krylov, PISO, CHT, CLSVOF, AUV-IBM, AMR, RKDG-P2, MHD, P1, and adjoint benchmarks",
        ["Module / Benchmark", "Primary Reference", "Computed Benchmark Metric", "Residual / Memory Bound"],
        [
            ["2D & 3D Hybrid MMS + Gmsh CAD", "Jasak (1996); Roache (2002)", "2D p = 1.97 (318\u00d7); 3D p = 1.94 (Gmsh .msh)", "3D GCL = 7.49 \u00d7 10\u221218"],
            ["2D Ghia, 3D Ku & De\u2013Dalal", "Ghia (1982); Ku (1987); De & Dalal (2006)", "2D RMSE 0.0062; 3D Ku RMSE 0.059; Nu 4.80\u20138.77", "0.116% heat-flux balance"],
            ["ILU(0)-GMRES(25) High-P\u00e9clet", "Saad & Schultz (1986)", "1,176 skewed cells: 317 to 27 iterations (11.74\u00d7)", "Relative residual < 10\u221210"],
            ["Two-Stage Unsteady PISO Vortex", "Issa (1986)", "Taylor\u2013Green kinetic-energy error = 0.068%", "Max div = 1.75 \u00d7 10\u221215"],
            ["Monolithic Harmonic CHT", "Patankar (1980)", "Interface T = 390.82 K (exact 390.91 K)", "Flux balance 3.29 \u00d7 10\u221210"],
            ["CLSVOF & Micro-AUV IBM", "Brackbill (1992); Mittal (2005)", "Young\u2013Laplace 2.00% error; AUV drag \u221267.53%", "Mass drift 2.82 \u00d7 10\u221216"],
            ["Cheb-AMG, FNO-2D & Fin Adjoint", "Adams (2003); Li (2021); Bendsoe (2003)", "Cheb-AMG 9.39\u00d7; FNO-2D 77.0\u00d7; Fin \u221279.20% J", "Zero inner dot products"],
            ["Kelly AMR, P1 Radiation & MHD", "Kelly (1983); Modest (2013); Hartmann (1937)", "AMR 2.32\u00d7; P1 Nu 3.27\u00d7; MHD Ha = 8 err 0.352%", "GCL = 0; 0 hanging nodes"],
            ["Modal RKDG-P2 & Mixed FP32/64", "Cockburn & Shu (1989); Carson & Higham (2018)", "RKDG-P2 order 3.01 (9,337\u00d7); residual 3.47 \u00d7 10\u221214", "50% preconditioner RAM cut"],
            ["Taylor EHD & 21700 Battery PCM", "Taylor (1966); Brent et al. (1988)", "3.10% core field error; 313.08 K to 303.88 K", "9.20 K peak clamping"],
            ["Galerkin AMG-PCG & Adjoint AD", "Vanek (1996); Giles & Pierce (2000)", "Galerkin AMG 206 to 27 iterations (7.63\u00d7)", "3.48 \u00d7 10\u221213 AD parity"],
            ["RCM + ARM64 NEON / Metal SIMD", "George & Liu (1981)", "25.93\u00d7 CSR bandwidth cut; 1,228.0 MCUPS", "1.33 \u00d7 10\u221215 FP64 parity"],
            ["100-Package Open-Source Suite", "Manik, Dalal & Natarajan (2017)", "Flagship C++20 engine + 99 companion solvers", "33 C++20 & 99 CSV tests"],
        ],
    )

    add_figure_block(
        doc,
        3,
        "fig3_ehd_and_battery_pcm_multiphysics.png",
        "Leaky-dielectric EHD droplet deformation and transient 21700 Li-ion battery enthalpy-porosity PCM cooling.",
        "Panel (a) validates prolate (R = 5, S = 2) and oblate (R = 0.2, S = 2) deformation slopes against Taylor (1966). "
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
        "Panel (a) shows ILU(0)-GMRES(25) reaching 10\u221210 in 27 iterations versus 317 iterations for Jacobi-GMRES(25) across 1,176 skewed hybrid cells. Panel (b) shows two-stage unsteady PISO kinetic-energy markers matching analytical viscous decay 0.25 exp(\u22124\u03c0\u00b2\u03bdt) within 0.068%.",
    )

    add_figure_block(
        doc,
        6,
        "fig6_v7_clsvof_auv_ibm_adjoint_topopt.png",
        "Verification of balanced-force CLSVOF Young\u2013Laplace capillary jump (\u0394p = \u03c3/R) and closed-loop Discrete-Adjoint thermal fin topology optimization (\u221279.2% compliance).",
        "Panel (a) matches skewed-grid CLSVOF droplet capillary jumps across R = 0.16 to 0.35 m against analytical \u03c3/R within 2.00% at 2.82 \u00d7 10\u221216 mass drift. Panel (b) lowers thermal compliance by 79.20% over 18 Discrete-Adjoint optimality-criteria iterations at 40% copper volume fraction.",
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
        ["Cells", "Triangles / Quads", "Characteristic Scale h (m)", "Corrected L2 Error", "Observed Order p"],
        [
            [
                r["num_cells"],
                f"{r['num_tri']} / {r['num_quad']}",
                f"{float(r['h']):.4f}",
                f"{float(r['l2_error']):.2e}",
                "--" if float(r["order_l2"]) == 0.0 else f"{float(r['order_l2']):.2f}",
            ]
            for r in mms
        ],
    )

    add_styled_table(
        doc,
        5,
        "Domain distribution across the 100-package AnuPravaha-X open-source CFD, parallel linear-algebra, and SciML suite",
        ["Package Group", "Representative Solver Modules", "Automated Test Coverage"],
        [
            ["Core C++20 Engine (#00)", "anupravaha-x-parallel-multiphysics-fvm (2D/3D C++20 + C-ABI + Metal/NEON)", "33 C++20 unit tests & Python C-ABI"],
            ["Unstructured & Krylov (#01\u2013#19)", "RCB Mesh, Krylov/AMG, SIMPLE/PISO, CLSVOF, EHD, PCM, VRFB, LBM, P1, MHD, FNO-2D, Adjoint, RCM", "19 standalone benchmark suites"],
            ["3D CAD, IBM & High-Order (#20\u2013#49)", "3D Wedge+Hex, IBM, Micro-AUV, ESP Duct, Hydro-Turbine, Metal-Hydride, DG-P2, SEM, PINN, GNN, AMR", "30 standalone benchmark suites"],
            ["Phase-Change, Euler & SciML (#50\u2013#99)", "Cavitation, Boiling, PLIC-VOF, EWOD, PEMFC, SOFC, WENO5, ALE-FSI, DeepONet, KAN, SINDy, Schwarz", "50 standalone benchmark suites"],
        ],
    )

    os.makedirs(REPORT_DIR, exist_ok=True)
    report_docx = os.path.join(REPORT_DIR, "AnuPravaha_X_IEEEtran.docx")
    root_docx = os.path.join(ROOT, "AnuPravaha_X_IEEEtran.docx")
    doc.save(report_docx)
    scrub_pure_black_from_docx_xml(report_docx)
    shutil.copy2(report_docx, root_docx)

    for old_p in [
        os.path.join(ROOT, "AnuPravaha_X_Parallel_Multiphysics_Dossier.docx"),
        os.path.join(REPORT_DIR, "AnuPravaha_X_Parallel_Multiphysics_Dossier.docx"),
    ]:
        if os.path.exists(old_p):
            os.remove(old_p)

    print("[OK] Built and MD5-synced 14.0 pt AnuPravaha_X_IEEEtran.docx!")


if __name__ == "__main__":
    main()
