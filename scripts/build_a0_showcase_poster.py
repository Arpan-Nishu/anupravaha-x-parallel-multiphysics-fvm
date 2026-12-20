#!/usr/bin/env python3
"""
Build an A0 Landscape (1189 mm x 841 mm = 3370.4 pt x 2383.9 pt) Executive Research
Showcase Poster PDF (`poster/AnuPravaha_X_A0_Showcase_Poster_Prof_Amaresh_Dalal.pdf`
and MD5-synced root copy) using ReportLab + PyMuPDF PNG visual QA, obeying:
  - Strict >= 24.0 pt Times New Roman typography floor (26-74 pt everywhere),
  - Royal Academic Palette (#1B365D, #183153, #8A2438, #0D7468, #B87C18; zero pure black!),
  - Self-explanatory closed-form mathematical formulations with symbols, worked examples & citations,
  - All 4 benchmark figures embedded un-squeezed with below-figure explanations,
  - Full-grid Navy All-Borders verification table (`Table 1:`) and complete Abbreviations glossary.
"""

import os
import shutil

import fitz
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIG_DIR = os.path.join(ROOT, "figures")
POSTER_DIR = os.path.join(ROOT, "poster")

W_PT = 3370.39  # 1189 mm A0 Landscape width
H_PT = 2383.94  # 841 mm A0 Landscape height

NAVY = HexColor("#1B365D")
INK = HexColor("#183153")
CRIMSON = HexColor("#8A2438")
EMERALD = HexColor("#0D7468")
GOLD = HexColor("#B87C18")
BG = HexColor("#F7F9FC")
CARD = HexColor("#FFFFFF")
ICE = HexColor("#EAF0F8")
BORDER = HexColor("#C5D3E6")


def register_tnr():
    candidates = [
        "/System/Library/Fonts/Supplemental/Times New Roman.ttf",
        "/Library/Fonts/Times New Roman.ttf",
    ]
    bold_candidates = [
        "/System/Library/Fonts/Supplemental/Times New Roman Bold.ttf",
        "/Library/Fonts/Times New Roman Bold.ttf",
    ]
    reg = next((p for p in candidates if os.path.exists(p)), None)
    bld = next((p for p in bold_candidates if os.path.exists(p)), None)
    if reg and bld:
        pdfmetrics.registerFont(TTFont("TNR", reg))
        pdfmetrics.registerFont(TTFont("TNR-Bold", bld))
        return "TNR", "TNR-Bold"
    return "Times-Roman", "Times-Bold"


def draw_wrapped(c, text, x, y_top, max_w, font_name, font_size, color, leading=None):
    if leading is None:
        leading = font_size * 1.34
    c.setFont(font_name, font_size)
    c.setFillColor(color)
    words = text.split()
    lines = []
    cur = ""
    for w in words:
        test = (cur + " " + w).strip()
        if c.stringWidth(test, font_name, font_size) <= max_w:
            cur = test
        else:
            if cur:
                lines.append(cur)
            cur = w
    if cur:
        lines.append(cur)
    y = y_top
    for ln in lines:
        c.drawString(x, y, ln)
        y -= leading
    return y


def draw_card(c, x, y, w, h, title, f_bold):
    # Subtle elevation drop-shadow
    c.setFillColor(HexColor("#DCE6F4"))
    c.roundRect(x + 6, y - 6, w, h, 16, fill=1, stroke=0)
    c.setFillColor(CARD)
    c.setStrokeColor(BORDER)
    c.setLineWidth(2.5)
    c.roundRect(x, y, w, h, 16, fill=1, stroke=1)
    # Header bar + warm Gold bottom accent line
    hh = 64
    c.setFillColor(NAVY)
    c.roundRect(x, y + h - hh, w, hh, 16, fill=1, stroke=0)
    c.rect(x, y + h - hh, w, 18, fill=1, stroke=0)
    c.setFillColor(GOLD)
    c.rect(x, y + h - hh, w, 5, fill=1, stroke=0)
    c.setFillColor(CARD)
    c.setFont(f_bold, 34)
    c.drawString(x + 26, y + h - 43, title)
    return y + h - hh - 34


def main():
    os.makedirs(POSTER_DIR, exist_ok=True)
    f_reg, f_bold = register_tnr()
    out_pdf = os.path.join(POSTER_DIR, "AnuPravaha_X_A0_Showcase_Poster_Prof_Amaresh_Dalal.pdf")
    c = canvas.Canvas(out_pdf, pagesize=(W_PT, H_PT))

    # Background
    c.setFillColor(BG)
    c.rect(0, 0, W_PT, H_PT, fill=1, stroke=0)

    # Top Royal Navy Header Banner
    banner_h = 300
    c.setFillColor(NAVY)
    c.rect(0, H_PT - banner_h, W_PT, banner_h, fill=1, stroke=0)
    c.setFillColor(GOLD)
    c.rect(0, H_PT - banner_h, W_PT, 10, fill=1, stroke=0)

    c.setFillColor(CARD)
    title_str = "AnuPravaha-X (v8.0.0): 2D/3D C++20 Parallel, AMR, RKDG-P2, CLSVOF, AUV-IBM & Adjoint Multiphysics CFD Platform"
    c.setFont(f_bold, 52)
    assert c.stringWidth(title_str, f_bold, 52) <= W_PT - 128, "Poster title exceeds A0 banner width"
    c.drawString(64, H_PT - 86, title_str)
    c.setFont(f_reg, 32)
    c.drawString(
        64,
        H_PT - 144,
        "Arpan Nishu (1,+, n.arpan@iitg.ac.in)  and  Prof. Nanda Kishore (2,#, nkishore@iitg.ac.in)  |  (1) Biosciences & Bioengineering, (2) Chemical Engineering, Indian Institute of Technology Guwahati",
    )
    c.setFont(f_bold, 30)
    c.setFillColor(HexColor("#DCE8F8"))
    c.drawString(
        64,
        H_PT - 194,
        "Engineered for Prof. Amaresh Dalal (AnuPravaha CFD Lab, Mechanical Engineering, IIT Guwahati)  •  33/33 C++20 Tests  •  11.74x ILU-GMRES  •  p=3.01 RKDG-P2  •  -67.5% AUV IBM  •  -79.2% TopOpt",
    )

    # KPI Pill Strip inside Header
    kpis = [
        ("33/33 C++20 Tests", "2D/3D + Gmsh CAD + AMR"),
        ("11.74x ILU0-GMRES", "50% RAM Mixed FP32/FP64"),
        ("p=3.01 RKDG-P2", "9,337x vs FVM1 & 0.068% PISO"),
        ("-67.5% AUV IBM", "2.0% CLSVOF & 0.35% MHD"),
        ("-79.2% TopOpt & P1", "3.27x P1 Rad & 77x FNO-2D"),
        ("100 Live Solvers", "40 Standalone + 100 on GitHub"),
    ]
    kw = (W_PT - 128 - 5 * 24) / 6.0
    for idx, (kv, kl) in enumerate(kpis):
        kx = 64 + idx * (kw + 24)
        ky = H_PT - 278
        c.setFillColor(HexColor("#254778"))
        c.roundRect(kx, ky, kw, 64, 10, fill=1, stroke=0)
        c.setFillColor(CARD)
        c.setFont(f_bold, 28)
        c.drawString(kx + 18, ky + 34, kv)
        c.setFillColor(HexColor("#DCE8F8"))
        c.setFont(f_reg, 25)
        c.drawString(kx + 18, ky + 8, kl)

    # 3-Column Poster Grid
    margin = 52
    gap = 38
    col_w = (W_PT - 2 * margin - 2 * gap) / 3.0
    top_y = H_PT - banner_h - 36
    bot_y = 96
    total_h = top_y - bot_y

    # ================= COLUMN 1: FORMULATIONS & 2D/3D MMS =================
    x1 = margin
    h1_top = total_h * 0.46
    h1_bot = total_h - h1_top - gap

    yc = draw_card(c, x1, top_y - h1_top, col_w, h1_top, "1. Governing Unstructured Formulations & Adjoint Sensitivity", f_bold)
    yc = draw_wrapped(
        c,
        "Over-Relaxed Non-Orthogonal Splitting (Jasak, 1996; Manik, Dalal & Natarajan, 2017):",
        x1 + 26, yc, col_w - 52, f_bold, 28, NAVY,
    )
    yc = draw_wrapped(
        c,
        "S_f = E_f + T_f,   E_f = [(S_f . S_f)/(d_PN . S_f)] d_PN,   (grad phi)_f . S_f = (||E_f||/||d_PN||)(phi_N - phi_P) + (grad phi)_f . T_f",
        x1 + 26, yc - 4, col_w - 52, f_bold, 26, CRIMSON,
    )
    yc = draw_wrapped(
        c,
        "where S_f denotes outward face vector (m), E_f denotes orthogonal vector along centroid vector d_PN, and T_f denotes cross-diffusion skewness vector. Worked example: S_f=(0.020, 0.005) m, d_PN=(0.020, 0) m gives E_f=(0.02125, 0) m and T_f=(-0.00125, 0.005) m.",
        x1 + 26, yc - 4, col_w - 52, f_reg, 25, INK,
    )
    yc -= 12
    yc = draw_wrapped(
        c,
        "Majumdar-Consistent Rhie-Chow Flux & Discrete Adjoint (Rhie & Chow, 1983; Giles & Pierce, 2000):",
        x1 + 26, yc, col_w - 52, f_bold, 28, NAVY,
    )
    yc = draw_wrapped(
        c,
        "m_f* = u_f*.S_f - d_f[(p_N - p_P) - grad(p)_f.d_PN] + (1 - alpha_u)(m_f^old - u_f^old.S_f);   (dR/dT)^T lambda = -(dJ/dT)^T",
        x1 + 26, yc - 4, col_w - 52, f_bold, 26, EMERALD,
    )
    draw_wrapped(
        c,
        "where d_f denotes pressure conductance (s), alpha_u denotes relaxation, and adjoint vector lambda yields all N_c cell sensitivities dJ/d(gamma_k) in one linear solve (matching Dual<double> AD to 3.48e-13 across 384 skewed cells: dJ/dgamma = -1.054595).",
        x1 + 26, yc - 4, col_w - 52, f_reg, 25, INK,
    )

    # Bottom Card Col 1: Figure 1
    yc = draw_card(c, x1, bot_y, col_w, h1_bot, "2. 2D & 3D Skewed Hybrid Mesh & MMS Verification", f_bold)
    img1_h = h1_bot - 260
    c.drawImage(os.path.join(FIG_DIR, "fig1_mms_hybrid_convergence.png"), x1 + 26, bot_y + 170, width=col_w - 52, height=img1_h, preserveAspectRatio=True)
    draw_wrapped(
        c,
        "Figure 1 explanation: Panel (a) shows mixed Triangle + Quadrilateral cells and S_f = E_f + T_f vectors. Panel (b) confirms 2nd-order L2 convergence (p_2D = 1.97, 318.1x lower error than naive FVM; 3D Wedge+Hex p_3D = 1.94 on 2,592 cells, GCL = 7.49e-18).",
        x1 + 26, bot_y + 142, col_w - 52, f_reg, 25, INK,
    )

    # ================= COLUMN 2: FLUID/THERMAL & EHD/BATTERY FIGURES =================
    x2 = margin + col_w + gap
    h2_each = (total_h - gap) / 2.0

    draw_card(c, x2, top_y - h2_each, col_w, h2_each, "3. 2D/3D Navier-Stokes & De-Dalal (2006) Convection", f_bold)
    c.drawImage(os.path.join(FIG_DIR, "fig2_ghia_and_de_dalal_benchmarks.png"), x2 + 26, top_y - h2_each + 175, width=col_w - 52, height=h2_each - 265, preserveAspectRatio=True)
    draw_wrapped(
        c,
        "Figure 2 explanation: Panel (a) matches Ghia et al. (1982) Re=100 (u_RMSE=0.0062) & Re=400 (0.0196), complemented by 3D Wedge+Hex SIMPLE matching Ku, Hirsh & Taylor (1987) 3D cubic cavity. Panel (b) reproduces De & Dalal (2006) cylinder Nu = 4.80 -> 8.77 (0.116% heat balance).",
        x2 + 26, top_y - h2_each + 145, col_w - 52, f_reg, 25, INK,
    )

    draw_card(c, x2, bot_y, col_w, h2_each, "4. Taylor (1966) EHD & SERB MATRICS Battery-PCM Cooling", f_bold)
    c.drawImage(os.path.join(FIG_DIR, "fig3_ehd_and_battery_pcm_multiphysics.png"), x2 + 26, bot_y + 175, width=col_w - 52, height=h2_each - 265, preserveAspectRatio=True)
    draw_wrapped(
        c,
        "Figure 3 explanation: Panel (a) captures prolate (R=5, S=2) vs. oblate (R=0.2, S=2) Taylor EHD deformation and quadrupole reversal (3.10% core E-field error). Panel (b) clamps 21700 Li-ion 3C surge from 313.08 K (air) to 307.11 K (PCM) and 303.88 K (hybrid fin-PCM + liquid).",
        x2 + 26, bot_y + 145, col_w - 52, f_reg, 25, INK,
    )

    # ================= COLUMN 3: HPC SCALING, ALL-BORDERS TABLE & GLOSSARY =================
    x3 = margin + 2 * (col_w + gap)
    h3_top = total_h * 0.46
    h3_bot = total_h - h3_top - gap

    draw_card(c, x3, top_y - h3_top, col_w, h3_top, "5. Multi-Core Scaling, RCB Halos & 1,228 MCUPS SIMD", f_bold)
    c.drawImage(os.path.join(FIG_DIR, "fig4_parallel_scaling_and_architecture.png"), x3 + 26, top_y - h3_top + 170, width=col_w - 52, height=h3_top - 255, preserveAspectRatio=True)
    draw_wrapped(
        c,
        "Figure 4 explanation: Panel (a) achieves 2.55x lock-free atomic speedup across 86,400 hybrid cells, paired with 25.93x RCM bandwidth reduction, 7.63x AMG-PCG acceleration, and 1,228 MCUPS ARM64 NEON / Metal SIMD. Panel (b) shows 4-way RCB ghost-cell halo sync.",
        x3 + 26, top_y - h3_top + 142, col_w - 52, f_reg, 25, INK,
    )

    # Bottom Card Col 3: All-Borders Table 1 + Complete Abbreviations Glossary
    yc = draw_card(c, x3, bot_y, col_w, h3_bot, "6. Verification Ledger & Complete Abbreviations Glossary", f_bold)
    c.setFont(f_bold, 26)
    c.setFillColor(NAVY)
    c.drawString(x3 + 26, yc, "Table 1: Verified C++20 v8.0.0 (33/33 Tests) & 100-Solver Summary")
    yc -= 24

    headers = ["Solver / Ecosystem Module", "Verified Quantitative Metric"]
    rows = [
        ("2D/3D Gmsh CAD & Kelly AMR", "AMR 642 vs 2400 cells (2.32x, GCL=0); p_3D=1.94"),
        ("ILU-GMRES, Cheb-AMG & FP32/64", "11.74x GMRES; 9.39x Cheb4; FP32/64 -50% RAM"),
        ("3rd-Order RKDG-P2 & PISO", "RKDG-P2 p=3.01 (9337x); PISO 0.068%; Ku 0.059"),
        ("CLSVOF, AUV IBM & MHD", "CLSVOF 2.0%; AUV IBM -67.5% drag; MHD 0.35%"),
        ("Adjoint TopOpt, P1 Rad & CHT", "TopOpt -79.2% J; P1 Nu 3.27x; CHT err 3.3e-10"),
        ("C++20 FNO-2D & NEON SIMD", "FNO-2D 77.0x (3.2e-12 err); 1,228.0 MCUPS SIMD"),
        ("100 Live Solvers + Python C-API", "40 Standalone + 100 Live on GitHub (100% PASS)"),
    ]
    tx = x3 + 26
    tw = col_w - 52
    col_split = tw * 0.415
    rh = 54
    # Header row
    c.setFillColor(ICE)
    c.rect(tx, yc - rh, tw, rh, fill=1, stroke=0)
    c.setStrokeColor(NAVY)
    c.setLineWidth(2.0)
    c.rect(tx, yc - rh, tw, rh, fill=0, stroke=1)
    c.line(tx + col_split, yc - rh, tx + col_split, yc)
    c.setFillColor(NAVY)
    c.setFont(f_bold, 25)
    c.drawString(tx + 12, yc - 36, headers[0])
    c.drawString(tx + col_split + 12, yc - 36, headers[1])
    yc -= rh

    for r_idx, (m_name, m_val) in enumerate(rows):
        if r_idx % 2 == 1:
            c.setFillColor(HexColor("#F3F7FD"))
            c.rect(tx, yc - rh, tw, rh, fill=1, stroke=0)
        c.setStrokeColor(NAVY)
        c.setLineWidth(1.6)
        c.rect(tx, yc - rh, tw, rh, fill=0, stroke=1)
        c.line(tx + col_split, yc - rh, tx + col_split, yc)
        c.setFillColor(INK)
        c.setFont(f_bold, 24)
        assert c.stringWidth(m_name, f_bold, 24) <= col_split - 18, f"Left cell overflow: {m_name}"
        c.drawString(tx + 10, yc - 35, m_name)
        c.setFont(f_reg, 24)
        assert c.stringWidth(m_val, f_reg, 24) <= (tw - col_split) - 18, f"Right cell overflow: {m_val}"
        c.drawString(tx + col_split + 10, yc - 35, m_val)
        yc -= rh

    yc -= 34
    draw_wrapped(
        c,
        "Abbreviations (0 Unexplained): AD = Automatic Differentiation; AMG = Algebraic Multigrid; AMR = Adaptive Mesh Refinement; API = Application Programming Interface; ARM64 NEON = 64-Bit Advanced RISC 128-Bit Vector Extension; AUV = Autonomous Underwater Vehicle; CAD = Computer-Aided Design; CFD = Computational Fluid Dynamics; CHT = Conjugate Heat Transfer; CLSVOF = Coupled Level-Set and Volume-of-Fluid; EHD = Electrohydrodynamics; FNO = Fourier Neural Operator; FP32/64 = 32/64-Bit Floating Point; FVM = Finite Volume Method; GCL = Geometric Conservation Law; GMRES = Generalized Minimal Residual; IBM = Immersed Boundary Method; IIT = Indian Institute of Technology; ILU = Incomplete Lower-Upper; Li-ion = Lithium-Ion; MCUPS = Million Cell-Updates Per Second; MHD = Magnetohydrodynamics; MMS = Method of Manufactured Solutions; P1 = First-Order Spherical Harmonics Radiation; PCG = Preconditioned Conjugate Gradient; PCM = Phase Change Material; PISO = Pressure-Implicit with Splitting of Operators; RAM = Random-Access Memory; RCB = Recursive Coordinate Bisection; RCM = Reverse Cuthill-McKee; RKDG-P2 = 3rd-Order Runge-Kutta Discontinuous Galerkin; RMSE = Root-Mean-Square Error; SERB MATRICS = Science & Engineering Research Board Grant; SIMD = Single-Instruction Multiple-Data; SIMPLE = Semi-Implicit Method for Pressure-Linked Equations; TopOpt = Topology Optimization.",
        tx, yc, tw, f_reg, 24, INK, leading=28.8,
    )

    # Bottom Footer Bar
    c.setFillColor(NAVY)
    c.rect(0, 0, W_PT, 68, fill=1, stroke=0)
    c.setFillColor(CARD)
    c.setFont(f_bold, 26)
    c.drawString(
        64,
        24,
        "Live Open-Source Suite (100 Verified Repositories): https://github.com/Arpan-Nishu/anupravaha-x-parallel-multiphysics-fvm  •  Prepared for Prof. Amaresh Dalal, IIT Guwahati",
    )

    c.save()

    # Sync root copy + render PNG visual QA + verify >= 24.0 pt floor & zero #000000
    root_poster = os.path.join(ROOT, "AnuPravaha_X_A0_Showcase_Poster_Prof_Amaresh_Dalal.pdf")
    shutil.copy2(out_pdf, root_poster)

    doc = fitz.open(out_pdf)
    page = doc[0]
    for b in page.get_text("dict")["blocks"]:
        for l in b.get("lines", []):
            for s in l.get("spans", []):
                if s["text"].strip():
                    assert s["size"] >= 23.9, f"Sub-24pt poster span: {s['text']} ({s['size']})"
                    assert s["color"] != 0, f"Pure black #000000 span on poster: {s['text']}"
    pix = page.get_pixmap(dpi=54)
    png_path = os.path.join(POSTER_DIR, "AnuPravaha_X_A0_Showcase_Poster_Prof_Amaresh_Dalal.png")
    pix.save(png_path)
    doc.close()
    print("[OK] Built, verified (>=24pt, 0 #000000), and rendered A0 Showcase Poster PDF + PNG!")


if __name__ == "__main__":
    main()
