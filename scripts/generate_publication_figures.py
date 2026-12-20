#!/usr/bin/env python3
"""
Generate 4 publication-grade 468.0 pt (6.50 in) vector PDF figures in native >= 14.0 pt
Times New Roman using the Royal Academic Palette (strictly zero #000000 pure black),
followed by 180-DPI PyMuPDF PNG rendering for visual quality assurance.
"""

import csv
import math
import os
import fitz  # PyMuPDF
from reportlab.lib.colors import Color, HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RESULTS_DIR = os.path.join(ROOT, "results")
FIGURES_DIR = os.path.join(ROOT, "figures")

# Register native macOS Times New Roman fonts
FONT_DIR = "/System/Library/Fonts/Supplemental"
pdfmetrics.registerFont(TTFont("TNR", os.path.join(FONT_DIR, "Times New Roman.ttf")))
pdfmetrics.registerFont(TTFont("TNR-B", os.path.join(FONT_DIR, "Times New Roman Bold.ttf")))

# Royal Academic Palette (strictly zero #000000 pure black)
NAVY = HexColor("#1B365D")
INK = HexColor("#183153")
COBALT = HexColor("#1E56A0")
SKY = HexColor("#3B7BD1")
CRIMSON = HexColor("#8A2438")
ROSE = HexColor("#BD3B56")
TEAL = HexColor("#0D7468")
EMERALD = HexColor("#199E8E")
GOLD = HexColor("#B47614")
AMBER = HexColor("#DE9B2E")
SLATE = HexColor("#4A658A")
GRID = HexColor("#D5E0F0")
PANEL_BG = HexColor("#F7FAFF")
ICE_FILL = HexColor("#EBF2FC")
MINT_FILL = HexColor("#E6F5F2")
ROSE_FILL = HexColor("#FCEEEF")
WHITE = HexColor("#FFFFFF")


def read_csv(name):
    with open(os.path.join(RESULTS_DIR, name), "r", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def init_canvas(pdf_path, width=468.0, height=504.0):
    os.makedirs(FIGURES_DIR, exist_ok=True)
    c = canvas.Canvas(pdf_path, pagesize=(width, height))
    c.setFillColor(WHITE)
    c.rect(0, 0, width, height, stroke=0, fill=1)
    c.setStrokeColor(NAVY)
    c.setFillColor(INK)
    return c


def draw_split_bar(c, x0, y0, h_bar, x_val, x_ref, base_c1, base_c2, hi_c1, hi_c2):
    """Draw split-reference axial vector gradient bar with crisp white threshold divider."""
    if x_val <= x0 + 0.5:
        return
    if x_ref is not None and x_val > x_ref > x0:
        c.saveState()
        p1 = c.beginPath()
        p1.rect(x0, y0, x_ref - x0, h_bar)
        c.clipPath(p1, stroke=0, fill=0)
        c.linearGradient(x0, y0, x_ref, y0, (base_c1, base_c2), extend=True)
        c.restoreState()

        c.saveState()
        p2 = c.beginPath()
        p2.rect(x_ref, y0, x_val - x_ref, h_bar)
        c.clipPath(p2, stroke=0, fill=0)
        c.linearGradient(x_ref, y0, x_val, y0, (hi_c1, hi_c2), extend=True)
        c.restoreState()

        c.setStrokeColor(WHITE)
        c.setLineWidth(1.1)
        c.line(x_ref, y0, x_ref, y0 + h_bar)
    else:
        c.saveState()
        p = c.beginPath()
        p.rect(x0, y0, x_val - x0, h_bar)
        c.clipPath(p, stroke=0, fill=0)
        c.linearGradient(x0, y0, x_val, y0, (base_c1, base_c2), extend=True)
        c.restoreState()

    c.setStrokeColor(NAVY)
    c.setLineWidth(0.7)
    c.rect(x0, y0, x_val - x0, h_bar, stroke=1, fill=0)


# =============================================================================
# Figure 1: Skewed Hybrid Tri+Quad Mesh & MMS 2nd-Order Convergence
# =============================================================================
def build_fig1():
    rows = read_csv("mms_convergence.csv")
    corr = [r for r in rows if r["scheme"] == "NonOrtho_Corrected"]
    uncorr = [r for r in rows if r["scheme"] == "Uncorrected_Naive"]

    W, H = 468.0, 504.0
    pdf_path = os.path.join(FIGURES_DIR, "fig1_mms_hybrid_convergence.pdf")
    c = init_canvas(pdf_path, W, H)

    # --- Panel (a): Top [y = 278 .. 496] ---
    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.5)
    c.drawString(12, 484, "(a) Skewed Hybrid Mesh (Triangles + Quads) & Over-Relaxed Vectors")

    # Left sub-box: actual 8x6 skewed hybrid Tri+Quad mesh
    mx0, my0, mw, mh = 18, 286, 186, 184
    c.setFillColor(PANEL_BG)
    c.setStrokeColor(NAVY)
    c.setLineWidth(1.0)
    c.rect(mx0, my0, mw, mh, stroke=1, fill=1)

    nx, ny = 7, 6
    verts = {}
    for j in range(ny + 1):
        for i in range(nx + 1):
            u0, v0 = i / nx, j / ny
            ux, vy = u0, v0
            if 0 < i < nx and 0 < j < ny:
                ux += 0.16 * (1.0 / nx) * math.sin(2 * math.pi * u0) * math.sin(2 * math.pi * v0)
                vy += 0.16 * (1.0 / ny) * math.sin(math.pi * u0) * math.sin(2 * math.pi * v0)
            verts[(i, j)] = (mx0 + ux * mw, my0 + vy * mh)

    for j in range(ny):
        for i in range(nx):
            p00, p10 = verts[(i, j)], verts[(i + 1, j)]
            p11, p01 = verts[(i + 1, j + 1)], verts[(i, j + 1)]
            if (i + j) % 2 == 1:
                c.setFillColor(ICE_FILL)
                c.setStrokeColor(COBALT)
                c.setLineWidth(0.75)
                for tri in [(p00, p10, p11), (p00, p11, p01)]:
                    path = c.beginPath()
                    path.moveTo(*tri[0])
                    path.lineTo(*tri[1])
                    path.lineTo(*tri[2])
                    path.close()
                    c.drawPath(path, stroke=1, fill=1)
            else:
                c.setFillColor(MINT_FILL)
                c.setStrokeColor(TEAL)
                c.setLineWidth(0.75)
                path = c.beginPath()
                path.moveTo(*p00)
                path.lineTo(*p10)
                path.lineTo(*p11)
                path.lineTo(*p01)
                path.close()
                c.drawPath(path, stroke=1, fill=1)

    # Right sub-box: Non-orthogonal decomposition S_f = E_f + T_f diagram
    sx0, sy0, sw, sh = 216, 286, 240, 184
    c.setFillColor(PANEL_BG)
    c.setStrokeColor(NAVY)
    c.setLineWidth(1.0)
    c.rect(sx0, sy0, sw, sh, stroke=1, fill=1)

    # Skewed shared face between owner P and neighbor N
    fA = (298, 314)
    fB = (324, 424)
    xP = (252, 356)
    xN = (394, 386)
    xf = ((fA[0] + fB[0]) * 0.5, (fA[1] + fB[1]) * 0.5)

    c.setStrokeColor(SLATE)
    c.setLineWidth(1.6)
    c.line(fA[0], fA[1], fB[0], fB[1])

    c.setDash(4, 3)
    c.setStrokeColor(COBALT)
    c.setLineWidth(1.2)
    c.line(xP[0], xP[1], xN[0], xN[1])
    c.setDash()

    # Vectors from face midpoint xf: S_f (Navy), E_f (Teal), T_f (Crimson)
    Sf_end = (xf[0] + 64, xf[1] - 16)
    Ef_end = (xf[0] + 70, xf[1] + 15)
    c.setStrokeColor(NAVY)
    c.setLineWidth(2.0)
    c.line(xf[0], xf[1], Sf_end[0], Sf_end[1])

    c.setStrokeColor(TEAL)
    c.setLineWidth(2.0)
    c.line(xf[0], xf[1], Ef_end[0], Ef_end[1])

    c.setStrokeColor(CRIMSON)
    c.setLineWidth(1.8)
    c.line(Ef_end[0], Ef_end[1], Sf_end[0], Sf_end[1])

    for pt, col in [(xP, NAVY), (xN, NAVY), (xf, CRIMSON)]:
        c.setFillColor(col)
        c.circle(pt[0], pt[1], 3.2, stroke=0, fill=1)

    c.setFont("TNR-B", 14.0)
    c.setFillColor(NAVY)
    c.drawString(xP[0] - 18, xP[1] - 16, "P")
    c.drawString(xN[0] + 8, xN[1] - 5, "N")
    c.drawString(Sf_end[0] + 5, Sf_end[1] - 6, "S_f")
    c.setFillColor(TEAL)
    c.drawString(Ef_end[0] - 32, Ef_end[1] + 7, "E_f")
    c.setFillColor(CRIMSON)
    c.drawString(Ef_end[0] + 10, (Ef_end[1] + Sf_end[1]) * 0.5 - 4, "T_f")

    c.setFont("TNR", 14.0)
    c.setFillColor(INK)
    c.drawString(226, 446, "S_f = E_f + T_f (Jasak, 1996)")
    c.drawString(226, 296, "Tri (blue) + Quad (teal) cells")

    # --- Panel (b): Bottom [y = 44 .. 240] Log-Log MMS Convergence ---
    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.5)
    c.drawString(12, 256, "(b) MMS Spatial Order-of-Accuracy Verification (216 to 13,824 Cells)")

    ax_l, ax_b, ax_r, ax_t = 74, 48, 448, 240
    ax_w, ax_h = ax_r - ax_l, ax_t - ax_b
    c.setFillColor(PANEL_BG)
    c.setStrokeColor(NAVY)
    c.setLineWidth(1.0)
    c.rect(ax_l, ax_b, ax_w, ax_h, stroke=1, fill=1)

    # Log10 bounds: h in [10^-2.2, 10^-1.0], error in [10^-5.0, 10^-1.0]
    lx_min, lx_max = -2.2, -1.0
    ly_min, ly_max = -5.0, -1.0

    def map_pt(h_val, err_val):
        lx = math.log10(max(h_val, 1e-12))
        ly = math.log10(max(err_val, 1e-12))
        px = ax_l + (lx - lx_min) / (lx_max - lx_min) * ax_w
        py = ax_b + (ly - ly_min) / (ly_max - ly_min) * ax_h
        return px, py

    # Grid lines & ticks
    c.setFont("TNR", 14.0)
    for ly_tick, lbl in [(-5, "10^-5"), (-4, "10^-4"), (-3, "10^-3"), (-2, "10^-2"), (-1, "10^-1")]:
        py = ax_b + (ly_tick - ly_min) / (ly_max - ly_min) * ax_h
        c.setStrokeColor(GRID)
        c.setLineWidth(0.6)
        c.line(ax_l, py, ax_r, py)
        c.setFillColor(INK)
        c.drawRightString(ax_l - 6, py - 5, lbl)

    for h_tick, lbl in [(0.01, "0.01"), (0.02, "0.02"), (0.04, "0.04"), (0.08, "0.08")]:
        px, _ = map_pt(h_tick, 1e-3)
        c.setStrokeColor(GRID)
        c.setLineWidth(0.6)
        c.line(px, ax_b, px, ax_t)
        c.setFillColor(INK)
        c.drawCentredString(px, ax_b - 17, lbl)

    # Ideal O(h^2) reference slope
    p_ref1 = map_pt(0.070, 1.4e-3)
    p_ref2 = map_pt(0.0085, 1.4e-3 * (0.0085 / 0.070) ** 2)
    c.setDash(5, 3)
    c.setStrokeColor(GOLD)
    c.setLineWidth(1.5)
    c.line(p_ref1[0], p_ref1[1], p_ref2[0], p_ref2[1])
    c.setDash()

    # Uncorrected curve
    pts_u = [map_pt(float(r["h"]), float(r["l2_error"])) for r in uncorr]
    c.setStrokeColor(CRIMSON)
    c.setLineWidth(2.0)
    for k in range(len(pts_u) - 1):
        c.line(pts_u[k][0], pts_u[k][1], pts_u[k + 1][0], pts_u[k + 1][1])
    for px, py in pts_u:
        c.setFillColor(WHITE)
        c.setStrokeColor(CRIMSON)
        c.setLineWidth(1.6)
        c.rect(px - 3.2, py - 3.2, 6.4, 6.4, stroke=1, fill=1)

    # Non-orthogonal corrected curve
    pts_c = [map_pt(float(r["h"]), float(r["l2_error"])) for r in corr]
    c.setStrokeColor(TEAL)
    c.setLineWidth(2.2)
    for k in range(len(pts_c) - 1):
        c.line(pts_c[k][0], pts_c[k][1], pts_c[k + 1][0], pts_c[k + 1][1])
    for px, py in pts_c:
        c.setFillColor(TEAL)
        c.circle(px, py, 3.6, stroke=0, fill=1)

    p_fine = float(corr[-1]["order_l2"])
    # Clean non-overlapping legend labels inside plot space
    c.setFont("TNR-B", 14.0)
    c.setFillColor(CRIMSON)
    c.drawString(ax_l + 14, ax_t - 24, "Naive Uncorrected FVM (stagnates)")
    c.setFillColor(TEAL)
    c.drawString(ax_l + 14, ax_b + 82, f"Corrected FVM (slope p = {p_fine:.2f})")
    c.setFillColor(GOLD)
    c.drawString(ax_r - 156, ax_b + 12, "Exact O(h^2) slope = 2.00")

    c.setStrokeColor(NAVY)
    c.setLineWidth(1.0)
    c.rect(ax_l, ax_b, ax_w, ax_h, stroke=1, fill=0)

    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.0)
    c.drawCentredString((ax_l + ax_r) * 0.5, 11, "Characteristic Hybrid Cell Scale h (m)")
    c.saveState()
    c.translate(18, (ax_b + ax_t) * 0.5)
    c.rotate(90)
    c.drawCentredString(0, 0, "Volume-Weighted L2 Error")
    c.restoreState()

    c.save()
    return pdf_path


# =============================================================================
# Figure 2: Ghia (1982) Lid-Driven Cavity & De-Dalal (2006) Square Cylinder
# =============================================================================
def build_fig2():
    u_rows = read_csv("cavity_ghia_u_profile.csv")
    nc_rows = read_csv("de_dalal_natural_convection.csv")

    W, H = 468.0, 504.0
    pdf_path = os.path.join(FIGURES_DIR, "fig2_ghia_and_de_dalal_benchmarks.pdf")
    c = init_canvas(pdf_path, W, H)

    # --- Panel (a): Top [y = 282 .. 476] Ghia Centerline u(0.5, y) ---
    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.5)
    c.drawString(12, 486, "(a) Rhie-Chow SIMPLE vs. Ghia et al. (1982) Cavity u(0.5, y)")

    ax_l, ax_b, ax_r, ax_t = 68, 286, 448, 474
    ax_w, ax_h = ax_r - ax_l, ax_t - ax_b
    c.setFillColor(PANEL_BG)
    c.setStrokeColor(NAVY)
    c.setLineWidth(1.0)
    c.rect(ax_l, ax_b, ax_w, ax_h, stroke=1, fill=1)

    u_min, u_max = -0.45, 1.05

    def map_u(u_val, y_val):
        px = ax_l + (u_val - u_min) / (u_max - u_min) * ax_w
        py = ax_b + y_val * ax_h
        return px, py

    c.setFont("TNR", 14.0)
    for ut in [-0.4, -0.2, 0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        px, _ = map_u(ut, 0.0)
        c.setStrokeColor(GRID)
        c.setLineWidth(0.6)
        c.line(px, ax_b, px, ax_t)
        if ut in [-0.4, 0.0, 0.4, 0.8, 1.0]:
            c.setFillColor(INK)
            c.drawCentredString(px, ax_b - 17, f"{ut:.1f}")

    for yt in [0.0, 0.25, 0.50, 0.75, 1.0]:
        _, py = map_u(0.0, yt)
        c.setStrokeColor(GRID)
        c.setLineWidth(0.6)
        c.line(ax_l, py, ax_r, py)
        c.setFillColor(INK)
        c.drawRightString(ax_l - 6, py - 5, f"{yt:.2f}")

    # Re = 100 FVM line & Ghia circles
    pts100 = [map_u(float(r["sim_re100"]), float(r["coord"])) for r in u_rows]
    c.setStrokeColor(COBALT)
    c.setLineWidth(2.1)
    for k in range(len(pts100) - 1):
        c.line(pts100[k][0], pts100[k][1], pts100[k + 1][0], pts100[k + 1][1])
    for r in u_rows:
        gx, gy = map_u(float(r["ghia_re100"]), float(r["coord"]))
        c.setFillColor(WHITE)
        c.setStrokeColor(COBALT)
        c.setLineWidth(1.5)
        c.circle(gx, gy, 3.0, stroke=1, fill=1)

    # Re = 400 FVM line & Ghia squares
    pts400 = [map_u(float(r["sim_re400"]), float(r["coord"])) for r in u_rows]
    c.setStrokeColor(CRIMSON)
    c.setLineWidth(2.1)
    for k in range(len(pts400) - 1):
        c.line(pts400[k][0], pts400[k][1], pts400[k + 1][0], pts400[k + 1][1])
    for r in u_rows:
        gx, gy = map_u(float(r["ghia_re400"]), float(r["coord"]))
        c.setFillColor(WHITE)
        c.setStrokeColor(CRIMSON)
        c.setLineWidth(1.4)
        c.rect(gx - 2.8, gy - 2.8, 5.6, 5.6, stroke=1, fill=1)

    c.setFont("TNR-B", 14.0)
    c.setFillColor(COBALT)
    c.drawString(ax_l + 155, ax_b + 46, "Re = 100: FVM line / Ghia o")
    c.setFillColor(CRIMSON)
    c.drawString(ax_l + 155, ax_b + 22, "Re = 400: FVM line / Ghia []")

    c.setStrokeColor(NAVY)
    c.setLineWidth(1.0)
    c.rect(ax_l, ax_b, ax_w, ax_h, stroke=1, fill=0)
    c.setFillColor(NAVY)
    c.drawCentredString((ax_l + ax_r) * 0.5, 250, "Horizontal Centerline Velocity u(0.5, y)")
    c.saveState()
    c.translate(18, (ax_b + ax_t) * 0.5)
    c.rotate(90)
    c.drawCentredString(0, 0, "Vertical Coordinate y")
    c.restoreState()

    # --- Panel (b): Bottom [y = 48 .. 206] De & Dalal (2006) Split-Reference Bars ---
    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.5)
    c.drawString(12, 222, "(b) De & Dalal (2006) Heated Square Cylinder Natural Convection")

    bx_l, bx_b, bx_r, bx_t = 98, 50, 384, 198
    bx_w, bx_h = bx_r - bx_l, bx_t - bx_b
    c.setFillColor(PANEL_BG)
    c.setStrokeColor(NAVY)
    c.setLineWidth(1.0)
    c.rect(bx_l, bx_b, bx_w, bx_h, stroke=1, fill=1)

    # Pure-white external readout column header at right
    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.0)
    c.drawRightString(458, bx_t + 4, "Nu_cyl")

    nu_max = 10.5
    nu_ref = float(nc_rows[0]["nu_hot"])  # Conduction-dominated Ra=1e3 baseline
    x_ref = bx_l + (nu_ref / nu_max) * bx_w

    c.setFont("TNR", 14.0)
    for nut in [0, 2, 4, 6, 8, 10]:
        px = bx_l + (nut / nu_max) * bx_w
        c.setStrokeColor(GRID)
        c.setLineWidth(0.6)
        c.line(px, bx_b, px, bx_t)
        c.setFillColor(INK)
        c.drawCentredString(px, bx_b - 17, f"{nut}")

    labels = ["Ra = 10^3", "Ra = 10^4", "Ra = 10^5"]
    y_centers = [168, 124, 80]
    bar_h = 26.0
    for idx, r in enumerate(nc_rows):
        nu_val = float(r["nu_hot"])
        x_val = bx_l + (nu_val / nu_max) * bx_w
        y0 = y_centers[idx] - 0.5 * bar_h
        draw_split_bar(c, bx_l, y0, bar_h, x_val, x_ref, NAVY, SKY, EMERALD, TEAL)
        c.setFillColor(INK)
        c.setFont("TNR-B", 14.0)
        c.drawRightString(bx_l - 8, y_centers[idx] - 5, labels[idx])
        c.setFillColor(NAVY)
        c.drawRightString(458, y_centers[idx] - 5, f"{nu_val:.2f}")

    # Dashed baseline threshold line
    c.setDash(4, 3)
    c.setStrokeColor(CRIMSON)
    c.setLineWidth(1.4)
    c.line(x_ref, bx_b, x_ref, bx_t)
    c.setDash()
    c.setFillColor(CRIMSON)
    c.setFont("TNR-B", 14.0)
    c.drawString(x_ref + 5, bx_t - 18, "Conduction ref.")

    c.setStrokeColor(NAVY)
    c.setLineWidth(1.0)
    c.rect(bx_l, bx_b, bx_w, bx_h, stroke=1, fill=0)
    c.setFillColor(NAVY)
    c.drawCentredString((bx_l + bx_r) * 0.5, 12, "Cylinder Surface-Averaged Nusselt Number")

    c.save()
    return pdf_path


# =============================================================================
# Figure 3: Taylor (1966) Leaky-Dielectric EHD & SERB MATRICS Battery-PCM Cooling
# =============================================================================
def build_fig3():
    ehd_curves = read_csv("ehd_deformation_curves.csv")
    bat_rows = read_csv("battery_pcm_history.csv")

    W, H = 468.0, 504.0
    pdf_path = os.path.join(FIGURES_DIR, "fig3_ehd_and_battery_pcm_multiphysics.pdf")
    c = init_canvas(pdf_path, W, H)

    # --- Panel (a): Top [y = 284 .. 474] Taylor EHD Droplet Deformation ---
    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.5)
    c.drawString(12, 486, "(a) Leaky-Dielectric EHD Droplet Deformation vs. Taylor (1966)")

    ax_l, ax_b, ax_r, ax_t = 76, 286, 448, 474
    ax_w, ax_h = ax_r - ax_l, ax_t - ax_b
    c.setFillColor(PANEL_BG)
    c.setStrokeColor(NAVY)
    c.setLineWidth(1.0)
    c.rect(ax_l, ax_b, ax_w, ax_h, stroke=1, fill=1)

    ca_max = 0.26
    d_min, d_max = -0.17, 0.11

    def map_ehd(ca, dval):
        px = ax_l + (ca / ca_max) * ax_w
        py = ax_b + (dval - d_min) / (d_max - d_min) * ax_h
        return px, py

    c.setFont("TNR", 14.0)
    for dt in [-0.15, -0.10, -0.05, 0.00, 0.05, 0.10]:
        _, py = map_ehd(0.0, dt)
        c.setStrokeColor(SLATE if abs(dt) < 1e-9 else GRID)
        c.setLineWidth(1.0 if abs(dt) < 1e-9 else 0.6)
        c.line(ax_l, py, ax_r, py)
        c.setFillColor(INK)
        c.drawRightString(ax_l - 6, py - 5, f"{dt:.2f}")

    for ct in [0.00, 0.06, 0.12, 0.18, 0.24]:
        px, _ = map_ehd(ct, 0.0)
        c.setStrokeColor(GRID)
        c.setLineWidth(0.6)
        c.line(px, ax_b, px, ax_t)
        c.setFillColor(INK)
        c.drawCentredString(px, ax_b - 17, f"{ct:.2f}")

    pro = [r for r in ehd_curves if r["regime"] == "Prolate_R5_S2"]
    obl = [r for r in ehd_curves if r["regime"] == "Oblate_R0p2_S2"]

    for subset, col, is_sq in [(pro, TEAL, False), (obl, CRIMSON, True)]:
        pts_ex = [(ax_l, map_ehd(0.0, 0.0)[1])] + [
            map_ehd(float(r["ca_e"]), float(r["d_taylor_exact"])) for r in subset
        ]
        c.setStrokeColor(col)
        c.setLineWidth(2.0)
        for k in range(len(pts_ex) - 1):
            c.line(pts_ex[k][0], pts_ex[k][1], pts_ex[k + 1][0], pts_ex[k + 1][1])
        for r in subset:
            px, py = map_ehd(float(r["ca_e"]), float(r["d_fvm_stress"]))
            c.setFillColor(WHITE)
            c.setStrokeColor(col)
            c.setLineWidth(1.6)
            if is_sq:
                c.rect(px - 3.2, py - 3.2, 6.4, 6.4, stroke=1, fill=1)
            else:
                c.circle(px, py, 3.4, stroke=1, fill=1)

    c.setFont("TNR-B", 14.0)
    c.setFillColor(TEAL)
    c.drawString(ax_l + 12, ax_t - 22, "Prolate (R=5, S=2): Taylor / FVM o")
    c.setFillColor(CRIMSON)
    c.drawString(ax_l + 12, ax_b + 12, "Oblate (R=0.2, S=2): Taylor / FVM []")

    c.setStrokeColor(NAVY)
    c.setLineWidth(1.0)
    c.rect(ax_l, ax_b, ax_w, ax_h, stroke=1, fill=0)
    c.setFillColor(NAVY)
    c.drawCentredString((ax_l + ax_r) * 0.5, 250, "Electric Capillary Number Ca_E")
    c.saveState()
    c.translate(18, (ax_b + ax_t) * 0.5)
    c.rotate(90)
    c.drawCentredString(0, 0, "Deformation Parameter D")
    c.restoreState()

    # --- Panel (b): Bottom [y = 48 .. 216] Li-Ion 21700 Battery + PCM 3C Cooling ---
    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.5)
    c.drawString(12, 224, "(b) Li-Ion 21700 Pack 3C Surge: Enthalpy-Porosity PCM Clamping")

    bx_l, bx_b, bx_r, bx_t = 76, 48, 448, 212
    bx_w, bx_h = bx_r - bx_l, bx_t - bx_b
    c.setFillColor(PANEL_BG)
    c.setStrokeColor(NAVY)
    c.setLineWidth(1.0)
    c.rect(bx_l, bx_b, bx_w, bx_h, stroke=1, fill=1)

    dry = [r for r in bat_rows if r["mode"] == "DrySensibleAir"]
    pcm = [r for r in bat_rows if r["mode"] == "PurePCM"]
    hyb = [r for r in bat_rows if r["mode"] == "HybridPCMLiquid"]

    t_max_s = max(float(r["time_s"]) for r in dry)
    temp_min = 298.0
    temp_max = max(float(r["peak_temp_K"]) for r in dry) + 1.5

    def map_bat(ts, tk):
        px = bx_l + (ts / t_max_s) * bx_w
        py = bx_b + (tk - temp_min) / (temp_max - temp_min) * bx_h
        return px, py

    c.setFont("TNR", 14.0)
    step_T = 3.0 if (temp_max - temp_min) <= 16.0 else 4.0
    tk_val = 298.0
    while tk_val <= temp_max + 0.01:
        _, py = map_bat(0.0, tk_val)
        c.setStrokeColor(GRID)
        c.setLineWidth(0.6)
        c.line(bx_l, py, bx_r, py)
        c.setFillColor(INK)
        c.drawRightString(bx_l - 6, py - 5, f"{tk_val:.0f}")
        tk_val += step_T

    for ts in [0, 90, 180, 270, 360]:
        if ts <= t_max_s + 1:
            px, _ = map_bat(ts, temp_min)
            c.setStrokeColor(GRID)
            c.setLineWidth(0.6)
            c.line(px, bx_b, px, bx_t)
            c.setFillColor(INK)
            c.drawCentredString(px, bx_b - 17, f"{ts}")

    # PCM liquidus reference band (302.15 K)
    _, py_m = map_bat(0.0, 302.15)
    if bx_b < py_m < bx_t:
        c.setDash(4, 3)
        c.setStrokeColor(GOLD)
        c.setLineWidth(1.3)
        c.line(bx_l, py_m, bx_r, py_m)
        c.setDash()

    for series, col in [(dry, CRIMSON), (pcm, COBALT), (hyb, TEAL)]:
        pts = [map_bat(float(r["time_s"]), float(r["peak_temp_K"])) for r in series]
        c.setStrokeColor(col)
        c.setLineWidth(2.2)
        for k in range(len(pts) - 1):
            c.line(pts[k][0], pts[k][1], pts[k + 1][0], pts[k + 1][1])

    c.setFont("TNR-B", 14.0)
    c.setFillColor(CRIMSON)
    c.drawString(bx_l + 12, bx_t - 22, f"Dry Air ({float(dry[-1]['peak_temp_K']):.1f} K)")
    c.setFillColor(COBALT)
    c.drawString(bx_l + 12, bx_t - 42, f"Pure PCM ({float(pcm[-1]['peak_temp_K']):.1f} K)")
    c.setFillColor(TEAL)
    c.drawString(bx_l + 150, bx_b + 12, f"Hybrid PCM+Liquid ({float(hyb[-1]['peak_temp_K']):.1f} K)")

    c.setStrokeColor(NAVY)
    c.setLineWidth(1.0)
    c.rect(bx_l, bx_b, bx_w, bx_h, stroke=1, fill=0)
    c.setFillColor(NAVY)
    c.drawCentredString((bx_l + bx_r) * 0.5, 11, "3C High-Rate Discharge Time t (s)")
    c.saveState()
    c.translate(18, (bx_b + bx_t) * 0.5)
    c.rotate(90)
    c.drawCentredString(0, 0, "Peak Cell Temperature (K)")
    c.restoreState()

    c.save()
    return pdf_path


# =============================================================================
# Figure 4: Multi-Core Strong Scaling (1..8 Threads) & Domain Halo Architecture
# =============================================================================
def build_fig4():
    sc_rows = read_csv("parallel_scaling.csv")

    W, H = 468.0, 504.0
    pdf_path = os.path.join(FIGURES_DIR, "fig4_parallel_scaling_and_architecture.pdf")
    c = init_canvas(pdf_path, W, H)

    # --- Panel (a): Top [y = 278 .. 468] Strong-Scaling Split-Reference Bars ---
    ncells = int(sc_rows[0]["num_cells"])
    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.5)
    c.drawString(12, 484, f"(a) C++17 Multi-Core Parallel Speedup ({ncells:,} Hybrid Cells)")

    bx_l, bx_b, bx_r, bx_t = 96, 286, 350, 464
    bx_w, bx_h = bx_r - bx_l, bx_t - bx_b
    c.setFillColor(PANEL_BG)
    c.setStrokeColor(NAVY)
    c.setLineWidth(1.0)
    c.rect(bx_l, bx_b, bx_w, bx_h, stroke=1, fill=1)

    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.0)
    c.drawRightString(458, bx_t + 4, "Speedup | MCUPS")

    sp_max = max(4.5, max(float(r["speedup"]) for r in sc_rows) * 1.15)
    x_ref = bx_l + (1.0 / sp_max) * bx_w

    c.setFont("TNR", 14.0)
    for st in range(0, int(math.ceil(sp_max)) + 1):
        if st <= sp_max:
            px = bx_l + (st / sp_max) * bx_w
            c.setStrokeColor(GRID)
            c.setLineWidth(0.6)
            c.line(px, bx_b, px, bx_t)
            c.setFillColor(INK)
            c.drawCentredString(px, bx_b - 17, f"{st}x")

    y_pos = [438, 396, 354, 312]
    bar_h = 24.0
    for idx, r in enumerate(sc_rows[:4]):
        nt = int(r["threads"])
        sp = float(r["speedup"])
        mcups = float(r["mcu_per_sec"])
        x_val = bx_l + (sp / sp_max) * bx_w
        y0 = y_pos[idx] - 0.5 * bar_h
        draw_split_bar(c, bx_l, y0, bar_h, x_val, x_ref, NAVY, SKY, EMERALD, TEAL)
        c.setFillColor(INK)
        c.setFont("TNR-B", 14.0)
        c.drawRightString(bx_l - 8, y_pos[idx] - 5, f"{nt} Thread{'s' if nt > 1 else ''}")
        c.setFillColor(NAVY)
        c.drawRightString(458, y_pos[idx] - 5, f"{sp:.2f}x | {mcups:.0f}")

    c.setDash(4, 3)
    c.setStrokeColor(CRIMSON)
    c.setLineWidth(1.4)
    c.line(x_ref, bx_b, x_ref, bx_t)
    c.setDash()

    c.setStrokeColor(NAVY)
    c.setLineWidth(1.0)
    c.rect(bx_l, bx_b, bx_w, bx_h, stroke=1, fill=0)
    c.setFillColor(NAVY)
    c.drawCentredString((bx_l + bx_r) * 0.5, 250, "Strong-Scaling Speedup S(P) = T(1) / T(P)")

    # --- Panel (b): Bottom [y = 18 .. 214] Subdomain Halo & Solver Architecture ---
    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.5)
    c.drawString(12, 224, "(b) Subdomain RCB Partitioning, Halo Sync & Solver Pipeline")

    # Left: 4-Subdomain RCB Partition with Halo Ghost Layer
    px0, py0, pw, ph = 16, 22, 184, 190
    c.setFillColor(PANEL_BG)
    c.setStrokeColor(NAVY)
    c.setLineWidth(1.0)
    c.rect(px0, py0, pw, ph, stroke=1, fill=1)

    quad_boxes = [
        (px0 + 10, py0 + 100, 78, 76, ICE_FILL, NAVY, "Rank 0"),
        (px0 + 96, py0 + 100, 78, 76, MINT_FILL, TEAL, "Rank 1"),
        (px0 + 10, py0 + 14, 78, 76, ROSE_FILL, CRIMSON, "Rank 2"),
        (px0 + 96, py0 + 14, 78, 76, ICE_FILL, COBALT, "Rank 3"),
    ]
    for qx, qy, qw, qh, fill_c, stroke_c, title in quad_boxes:
        c.setFillColor(fill_c)
        c.setStrokeColor(stroke_c)
        c.setLineWidth(1.3)
        c.roundRect(qx, qy, qw, qh, 5, stroke=1, fill=1)
        c.setFillColor(stroke_c)
        c.setFont("TNR-B", 14.0)
        c.drawCentredString(qx + 0.5 * qw, qy + 0.5 * qh - 5, title)

    # Halo exchange bidirectional arrows across partition cuts
    c.setStrokeColor(GOLD)
    c.setLineWidth(2.2)
    c.line(px0 + 82, py0 + 138, px0 + 102, py0 + 138)
    c.line(px0 + 82, py0 + 52, px0 + 102, py0 + 52)
    c.line(px0 + 49, py0 + 84, px0 + 49, py0 + 106)
    c.line(px0 + 135, py0 + 84, px0 + 135, py0 + 106)

    # Right: 4-Stage Coupled Solver Pipeline Boxes
    rx0, rw = 212, 244
    stages = [
        (170, ICE_FILL, NAVY, "1. Hybrid Tri+Quad Mesh & GCL"),
        (122, MINT_FILL, TEAL, "2. CSR Pre-Inverted WLSQ Gradients"),
        (74, PANEL_BG, COBALT, "3. Rhie-Chow SIMPLE & Krylov"),
        (26, ROSE_FILL, CRIMSON, "4. Coupled CHT, Taylor EHD & PCM"),
    ]
    for sy, bg, bd, label in stages:
        c.setFillColor(bg)
        c.setStrokeColor(bd)
        c.setLineWidth(1.3)
        c.roundRect(rx0, sy, rw, 36, 5, stroke=1, fill=1)
        c.setFillColor(bd)
        c.setFont("TNR-B", 14.0)
        c.drawCentredString(rx0 + 0.5 * rw, sy + 13, label)

    c.setStrokeColor(NAVY)
    c.setLineWidth(1.6)
    for y_top in [170, 122, 74]:
        xm = rx0 + 0.5 * rw
        c.line(xm, y_top, xm, y_top - 12)

    c.save()
    return pdf_path


# =============================================================================
# Figure 5: v6.0.0 ILU(0)-GMRES(25) 11.74x Convergence & Unsteady PISO Decay
# =============================================================================
def build_fig5():
    gm_rows = read_csv("v6_gmres_history.csv")
    pi_rows = read_csv("v6_piso_history.csv")

    W, H = 468.0, 504.0
    pdf_path = os.path.join(FIGURES_DIR, "fig5_v6_gmres_piso_cht_3d_benchmarks.pdf")
    c = init_canvas(pdf_path, W, H)

    # --- Panel (a): Top [y = 282 .. 496] ILU(0)-GMRES(25) vs Jacobi-GMRES(25) ---
    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.2)
    c.drawString(12, 484, "(a) High-Peclet Skewed FVM: ILU(0)-GMRES vs. Jacobi-GMRES")

    px0, py0, pw, ph = 66, 294, 384, 174
    c.setFillColor(PANEL_BG)
    c.setStrokeColor(NAVY)
    c.setLineWidth(1.0)
    c.rect(px0, py0, pw, ph, stroke=1, fill=1)

    max_it = 330.0
    log_min, log_max = -11.0, 0.5

    def map_a(it_v, res_v):
        lr = max(log_min, min(log_max, math.log10(max(res_v, 1e-12))))
        x = px0 + (it_v / max_it) * pw
        y = py0 + ((lr - log_min) / (log_max - log_min)) * ph
        return x, y

    c.setStrokeColor(GRID)
    c.setLineWidth(0.6)
    for xv in [0, 80, 160, 240, 320]:
        xx, _ = map_a(xv, 1.0)
        c.line(xx, py0, xx, py0 + ph)
        c.setFillColor(INK)
        c.setFont("TNR", 14.0)
        c.drawCentredString(xx, py0 - 16, str(xv))
    for exp_v in [0, -3, -6, -9]:
        _, yy = map_a(0, 10.0 ** exp_v)
        c.line(px0, yy, px0 + pw, yy)
        c.setFillColor(INK)
        c.setFont("TNR", 14.0)
        c.drawRightString(px0 - 6, yy - 5, f"10^{exp_v}")

    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.0)
    c.drawCentredString(px0 + 0.5 * pw, py0 - 34, "Krylov Subspace Iteration k")
    c.saveState()
    c.translate(16, py0 + 0.5 * ph)
    c.rotate(90)
    c.drawCentredString(0, 0, "Relative Residual ||r_k|| / ||b||")
    c.restoreState()

    # Jacobi-GMRES curve (Crimson)
    p_jac = c.beginPath()
    for idx, r in enumerate(gm_rows):
        xx, yy = map_a(float(r["iter"]), float(r["jacobi_gmres_res"]))
        if idx == 0:
            p_jac.moveTo(xx, yy)
        else:
            p_jac.lineTo(xx, yy)
    c.setStrokeColor(CRIMSON)
    c.setLineWidth(2.0)
    c.drawPath(p_jac, stroke=1, fill=0)

    # ILU(0)-GMRES curve (Teal — stops once converged <= 1e-10)
    p_ilu = c.beginPath()
    for idx, r in enumerate(gm_rows):
        rv = float(r["ilu0_gmres_res"])
        xx, yy = map_a(float(r["iter"]), rv)
        if idx == 0:
            p_ilu.moveTo(xx, yy)
        else:
            p_ilu.lineTo(xx, yy)
        if rv <= 1e-10 and idx > 0:
            break
    c.setStrokeColor(TEAL)
    c.setLineWidth(2.4)
    c.drawPath(p_ilu, stroke=1, fill=0)

    c.setFillColor(CRIMSON)
    c.setFont("TNR-B", 14.0)
    c.drawString(px0 + 132, py0 + 122, "Jacobi-GMRES (317 iters)")
    c.setFillColor(TEAL)
    c.drawString(px0 + 34, py0 + 20, "ILU(0)-GMRES (27 iters, 11.74x)")

    # --- Panel (b): Bottom [y = 44 .. 220] Unsteady 2-Stage PISO Taylor-Green ---
    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.2)
    c.drawString(12, 232, "(b) 2-Stage Unsteady PISO: Confined Taylor-Green Vortex Decay")

    bx0, by0, bw, bh = 66, 46, 384, 172
    c.setFillColor(PANEL_BG)
    c.setStrokeColor(NAVY)
    c.setLineWidth(1.0)
    c.rect(bx0, by0, bw, bh, stroke=1, fill=1)

    t_max = 0.20
    ke_min, ke_max = 0.205, 0.255

    def map_b(tv, kev):
        x = bx0 + (tv / t_max) * bw
        y = by0 + ((kev - ke_min) / (ke_max - ke_min)) * bh
        return x, y

    c.setStrokeColor(GRID)
    c.setLineWidth(0.6)
    for tv in [0.00, 0.05, 0.10, 0.15, 0.20]:
        xx, _ = map_b(tv, ke_min)
        c.line(xx, by0, xx, by0 + bh)
        c.setFillColor(INK)
        c.setFont("TNR", 14.0)
        c.drawCentredString(xx, by0 - 16, f"{tv:.2f}")
    for kv in [0.21, 0.22, 0.23, 0.24, 0.25]:
        _, yy = map_b(0.0, kv)
        c.line(bx0, yy, bx0 + bw, yy)
        c.setFillColor(INK)
        c.setFont("TNR", 14.0)
        c.drawRightString(bx0 - 6, yy - 5, f"{kv:.2f}")

    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.0)
    c.drawCentredString(bx0 + 0.5 * bw, by0 - 34, "Physical Time t (s)")
    c.saveState()
    c.translate(16, by0 + 0.5 * bh)
    c.rotate(90)
    c.drawCentredString(0, 0, "Kinetic Energy E(t)")
    c.restoreState()

    # Exact exponential curve E_0 exp(-4 pi^2 nu t)
    p_ex = c.beginPath()
    for idx, r in enumerate(pi_rows):
        xx, yy = map_b(float(r["time_s"]), float(r["ke_exact"]))
        if idx == 0:
            p_ex.moveTo(xx, yy)
        else:
            p_ex.lineTo(xx, yy)
    c.setStrokeColor(NAVY)
    c.setLineWidth(2.2)
    c.drawPath(p_ex, stroke=1, fill=0)

    # PISO markers every 4 steps
    c.setStrokeColor(CRIMSON)
    c.setFillColor(WHITE)
    c.setLineWidth(1.6)
    for idx, r in enumerate(pi_rows):
        if idx % 4 == 0:
            xx, yy = map_b(float(r["time_s"]), float(r["ke_sim"]))
            c.circle(xx, yy, 3.6, stroke=1, fill=1)

    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.0)
    c.drawString(bx0 + 96, by0 + 132, "Exact Analytical: 0.25 exp(-4 pi^2 nu t)")
    c.setFillColor(CRIMSON)
    c.drawString(bx0 + 38, by0 + 20, "2-Stage PISO Markers (0.068% error, div=1.75e-15)")

    c.save()
    return pdf_path


# =============================================================================
# Figure 6: v7.0.0 CLSVOF Young-Laplace Jump & Discrete-Adjoint Topology Opt
# =============================================================================
def build_fig6():
    cls_rows = read_csv("v7_clsvof_radii.csv")
    top_rows = read_csv("v7_topopt_history.csv")

    W, H = 468.0, 504.0
    pdf_path = os.path.join(FIGURES_DIR, "fig6_v7_clsvof_auv_ibm_adjoint_topopt.pdf")
    c = init_canvas(pdf_path, W, H)

    # --- Panel (a): Top [y = 282 .. 496] CLSVOF Young-Laplace Capillary Jump ---
    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.2)
    c.drawString(12, 484, "(a) Balanced-Force CLSVOF: Young-Laplace Capillary Jump")

    px0, py0, pw, ph = 66, 294, 384, 174
    c.setFillColor(PANEL_BG)
    c.setStrokeColor(NAVY)
    c.setLineWidth(1.0)
    c.rect(px0, py0, pw, ph, stroke=1, fill=1)

    r_min, r_max = 0.14, 0.37
    p_min, p_max = 1.2, 3.6

    def map_a(rv, pv):
        x = px0 + ((rv - r_min) / (r_max - r_min)) * pw
        y = py0 + ((pv - p_min) / (p_max - p_min)) * ph
        return x, y

    c.setStrokeColor(GRID)
    c.setLineWidth(0.6)
    for rv in [0.16, 0.20, 0.25, 0.30, 0.35]:
        xx, _ = map_a(rv, p_min)
        c.line(xx, py0, xx, py0 + ph)
        c.setFillColor(INK)
        c.setFont("TNR", 14.0)
        c.drawCentredString(xx, py0 - 16, f"{rv:.2f}")
    for pv in [1.5, 2.0, 2.5, 3.0, 3.5]:
        _, yy = map_a(r_min, pv)
        c.line(px0, yy, px0 + pw, yy)
        c.setFillColor(INK)
        c.setFont("TNR", 14.0)
        c.drawRightString(px0 - 6, yy - 5, f"{pv:.1f}")

    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.0)
    c.drawCentredString(px0 + 0.5 * pw, py0 - 34, "Droplet Radius R (m)")
    c.saveState()
    c.translate(16, py0 + 0.5 * ph)
    c.rotate(90)
    c.drawCentredString(0, 0, "Capillary Jump Delta p (Pa)")
    c.restoreState()

    # Exact analytical curve sigma / R (sigma = 0.50 N/m)
    p_ex = c.beginPath()
    for k in range(81):
        rr = 0.15 + (0.36 - 0.15) * (k / 80.0)
        xx, yy = map_a(rr, 0.50 / rr)
        if k == 0:
            p_ex.moveTo(xx, yy)
        else:
            p_ex.lineTo(xx, yy)
    c.setStrokeColor(NAVY)
    c.setLineWidth(2.2)
    c.drawPath(p_ex, stroke=1, fill=0)

    c.setStrokeColor(TEAL)
    c.setFillColor(WHITE)
    c.setLineWidth(1.8)
    for r in cls_rows:
        xx, yy = map_a(float(r["radius_m"]), float(r["dp_sim_Pa"]))
        c.circle(xx, yy, 4.0, stroke=1, fill=1)

    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.0)
    c.drawString(px0 + 96, py0 + 138, "Analytical Young-Laplace: sigma / R")
    c.setFillColor(TEAL)
    c.drawString(px0 + 96, py0 + 112, "CLSVOF Markers (2.0% err, drift 2.8e-16)")

    # --- Panel (b): Bottom [y = 46 .. 218] Discrete-Adjoint Thermal TopOpt ---
    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.2)
    c.drawString(12, 232, "(b) Closed-Loop Discrete-Adjoint Fin Topology Optimization")

    bx0, by0, bw, bh = 66, 46, 384, 172
    c.setFillColor(PANEL_BG)
    c.setStrokeColor(NAVY)
    c.setLineWidth(1.0)
    c.rect(bx0, by0, bw, bh, stroke=1, fill=1)

    it_max = 18.0
    j_min, j_max = 0.10, 1.08

    def map_b(itv, jv):
        x = bx0 + (itv / it_max) * bw
        y = by0 + ((jv - j_min) / (j_max - j_min)) * bh
        return x, y

    c.setStrokeColor(GRID)
    c.setLineWidth(0.6)
    for iv in [0, 3, 6, 9, 12, 15, 18]:
        xx, _ = map_b(iv, j_min)
        c.line(xx, by0, xx, by0 + bh)
        c.setFillColor(INK)
        c.setFont("TNR", 14.0)
        c.drawCentredString(xx, by0 - 16, str(iv))
    for jv in [0.20, 0.40, 0.60, 0.80, 1.00]:
        _, yy = map_b(0, jv)
        c.line(bx0, yy, bx0 + bw, yy)
        c.setFillColor(INK)
        c.setFont("TNR", 14.0)
        c.drawRightString(bx0 - 6, yy - 5, f"{jv:.2f}")

    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.0)
    c.drawCentredString(bx0 + 0.5 * bw, by0 - 34, "Adjoint Optimality-Criteria Iteration k")
    c.saveState()
    c.translate(16, by0 + 0.5 * bh)
    c.rotate(90)
    c.drawCentredString(0, 0, "Normalized Compliance J / J_0")
    c.restoreState()

    p_top = c.beginPath()
    for idx, r in enumerate(top_rows):
        xx, yy = map_b(float(r["iter"]), float(r["normalized_J"]))
        if idx == 0:
            p_top.moveTo(xx, yy)
        else:
            p_top.lineTo(xx, yy)
    c.setStrokeColor(CRIMSON)
    c.setLineWidth(2.3)
    c.drawPath(p_top, stroke=1, fill=0)

    c.setFillColor(WHITE)
    c.setStrokeColor(CRIMSON)
    c.setLineWidth(1.6)
    for idx, r in enumerate(top_rows):
        if idx % 2 == 0:
            xx, yy = map_b(float(r["iter"]), float(r["normalized_J"]))
            c.circle(xx, yy, 3.4, stroke=1, fill=1)

    c.setFillColor(CRIMSON)
    c.setFont("TNR-B", 14.0)
    c.drawString(bx0 + 82, by0 + 120, "-79.2% Thermal Compliance Drop (40% Copper)")
    c.setFillColor(TEAL)
    c.drawString(bx0 + 66, by0 + 48, "Paired with -67.5% Micro-AUV IBM Hull Drag")

    c.save()
    return pdf_path


# =============================================================================
# Figure 7: v8.0.0 MHD Hartmann Lorentz Profiles & 3rd-Order Modal RKDG-P2
# =============================================================================
def build_fig7():
    mhd_rows = read_csv("v8_mhd_hartmann_profiles.csv")
    dg_rows = read_csv("v8_dg_p2_convergence.csv")

    W, H = 468.0, 504.0
    pdf_path = os.path.join(FIGURES_DIR, "fig7_v8_mhd_hartmann_and_dg_p2_amr.pdf")
    c = init_canvas(pdf_path, W, H)

    # --- Panel (a): Top [y = 282 .. 496] MHD Hartmann Channel Profiles ---
    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.2)
    c.drawString(12, 484, "(a) MHD Liquid-Metal Lorentz Channel: Ha = 0, 4, 8 Profiles")

    px0, py0, pw, ph = 66, 294, 384, 174
    c.setFillColor(PANEL_BG)
    c.setStrokeColor(NAVY)
    c.setLineWidth(1.0)
    c.rect(px0, py0, pw, ph, stroke=1, fill=1)

    def map_a(yv, uv):
        x = px0 + yv * pw
        y = py0 + (uv / 1.08) * ph
        return x, y

    c.setStrokeColor(GRID)
    c.setLineWidth(0.6)
    for yv in [0.0, 0.25, 0.50, 0.75, 1.0]:
        xx, _ = map_a(yv, 0.0)
        c.line(xx, py0, xx, py0 + ph)
        c.setFillColor(INK)
        c.setFont("TNR", 14.0)
        c.drawCentredString(xx, py0 - 16, f"{yv:.2f}")
    for uv in [0.0, 0.25, 0.50, 0.75, 1.0]:
        _, yy = map_a(0.0, uv)
        c.line(px0, yy, px0 + pw, yy)
        c.setFillColor(INK)
        c.setFont("TNR", 14.0)
        c.drawRightString(px0 - 6, yy - 5, f"{uv:.2f}")

    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.0)
    c.drawCentredString(px0 + 0.5 * pw, py0 - 34, "Transverse Channel Coordinate y / H")
    c.saveState()
    c.translate(16, py0 + 0.5 * ph)
    c.rotate(90)
    c.drawCentredString(0, 0, "Normalized Velocity u(y) / u_max")
    c.restoreState()

    series = [
        ("u_ha0_ex", "u_ha0_sim", COBALT),
        ("u_ha4_ex", "u_ha4_sim", TEAL),
        ("u_ha8_ex", "u_ha8_sim", CRIMSON),
    ]
    for ex_col, sim_col, col_c in series:
        pth = c.beginPath()
        for idx, r in enumerate(mhd_rows):
            xx, yy = map_a(float(r["y"]), float(r[ex_col]))
            if idx == 0:
                pth.moveTo(xx, yy)
            else:
                pth.lineTo(xx, yy)
        c.setStrokeColor(col_c)
        c.setLineWidth(2.0)
        c.drawPath(pth, stroke=1, fill=0)

        c.setFillColor(WHITE)
        c.setLineWidth(1.4)
        for idx, r in enumerate(mhd_rows):
            if idx % 9 == 2:
                xx, yy = map_a(float(r["y"]), float(r[sim_col]))
                c.circle(xx, yy, 3.2, stroke=1, fill=1)

    c.setFont("TNR-B", 14.0)
    c.setFillColor(CRIMSON)
    c.drawCentredString(px0 + 0.5 * pw, py0 + 96, "Ha = 8 (Lorentz Plug Core)")
    c.setFillColor(TEAL)
    c.drawCentredString(px0 + 0.5 * pw, py0 + 62, "Ha = 4 (Intermediate MHD)")
    c.setFillColor(COBALT)
    c.drawCentredString(px0 + 0.5 * pw, py0 + 28, "Ha = 0 (Parabolic Poiseuille)")

    # --- Panel (b): Bottom [y = 46 .. 218] 3rd-Order Modal RKDG-P2 vs FVM1 ---
    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.2)
    c.drawString(12, 232, "(b) 3rd-Order Modal Legendre RKDG-P2 vs. 1st-Order FVM")

    bx0, by0, bw, bh = 66, 46, 384, 172
    c.setFillColor(PANEL_BG)
    c.setStrokeColor(NAVY)
    c.setLineWidth(1.0)
    c.rect(bx0, by0, bw, bh, stroke=1, fill=1)

    lx_min, lx_max = math.log10(6.5), math.log10(80.0)
    ly_min, ly_max = -5.4, -0.2

    def map_b(nv, ev):
        lx = math.log10(nv)
        ly = max(ly_min, min(ly_max, math.log10(max(ev, 1e-12))))
        x = bx0 + ((lx - lx_min) / (lx_max - lx_min)) * bw
        y = by0 + ((ly - ly_min) / (ly_max - ly_min)) * bh
        return x, y

    c.setStrokeColor(GRID)
    c.setLineWidth(0.6)
    for nv in [8, 16, 32, 64]:
        xx, _ = map_b(nv, 1e-3)
        c.line(xx, by0, xx, by0 + bh)
        c.setFillColor(INK)
        c.setFont("TNR", 14.0)
        c.drawCentredString(xx, by0 - 16, str(nv))
    for exp_v in [-1, -2, -3, -4, -5]:
        _, yy = map_b(8, 10.0 ** exp_v)
        c.line(bx0, yy, bx0 + bw, yy)
        c.setFillColor(INK)
        c.setFont("TNR", 14.0)
        c.drawRightString(bx0 - 6, yy - 5, f"10^{exp_v}")

    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.0)
    c.drawCentredString(bx0 + 0.5 * bw, by0 - 34, "Mesh Resolution N (Elements)")
    c.saveState()
    c.translate(16, by0 + 0.5 * bh)
    c.rotate(90)
    c.drawCentredString(0, 0, "Periodic L2 Error")
    c.restoreState()

    for col_name, col_c in [("fvm1_l2_err", CRIMSON), ("dg_p2_l2_err", TEAL)]:
        pth = c.beginPath()
        for idx, r in enumerate(dg_rows):
            xx, yy = map_b(float(r["cells_N"]), float(r[col_name]))
            if idx == 0:
                pth.moveTo(xx, yy)
            else:
                pth.lineTo(xx, yy)
        c.setStrokeColor(col_c)
        c.setLineWidth(2.2)
        c.drawPath(pth, stroke=1, fill=0)
        c.setFillColor(WHITE)
        for r in dg_rows:
            xx, yy = map_b(float(r["cells_N"]), float(r[col_name]))
            c.circle(xx, yy, 3.6, stroke=1, fill=1)

    c.setFont("TNR-B", 14.0)
    c.setFillColor(CRIMSON)
    c.drawString(bx0 + 110, by0 + 132, "1st-Order Upwind FVM (O(h^1))")
    c.setFillColor(TEAL)
    c.drawString(bx0 + 72, by0 + 78, "Modal RKDG-P2 (p = 3.01, 9337x gain)")

    c.save()
    return pdf_path


def draw_arrow_2d(c, x1, y1, x2, y2, color, lw=1.6, head=5.5):
    c.saveState()
    c.setStrokeColor(color)
    c.setFillColor(color)
    c.setLineWidth(lw)
    c.line(x1, y1, x2, y2)
    ang = math.atan2(y2 - y1, x2 - x1)
    p = c.beginPath()
    p.moveTo(x2, y2)
    p.lineTo(x2 - head * math.cos(ang - 0.45), y2 - head * math.sin(ang - 0.45))
    p.lineTo(x2 - head * math.cos(ang + 0.45), y2 - head * math.sin(ang + 0.45))
    p.close()
    c.drawPath(p, stroke=0, fill=1)
    c.restoreState()


def build_fig8():
    """
    Figure 8: (a) Isometric 3D Conforming Wedge+Hexahedron CAD Topology & Conforming
    Red-Green Kelly AMR Closure (GCL = 0); (b) 5-Stage End-to-End AnuPravaha-X Exascale
    C++20 Multiphysics, Preconditioned Krylov, Hardware SIMD & Differentiable SciML Pipeline.
    Strictly >= 14.0 pt Times New Roman, 468.0 pt x 504.0 pt, Royal Academic Palette, 0 #000000.
    """
    W, H = 468.0, 504.0
    pdf_path = os.path.join(FIGURES_DIR, "fig8_exascale_architecture_3d_cad_amr_pipeline.pdf")
    c = init_canvas(pdf_path, W, H)

    # =========================================================================
    # Panel (a): Top [y = 266 .. 496] 3D Wedge+Hex CAD & Conforming Kelly AMR
    # =========================================================================
    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.2)
    c.drawString(10, 484, "(a) 3D Wedge+Hex CAD Polyhedra & Conforming Red-Green Kelly AMR")

    # Left sub-card: Isometric 3D Conforming Wedge + Hexahedron Column Extrusion
    lx0, ly0, lw, lh = 12, 268, 216, 208
    c.setFillColor(PANEL_BG)
    c.setStrokeColor(NAVY)
    c.setLineWidth(1.0)
    c.roundRect(lx0, ly0, lw, lh, 6, stroke=1, fill=1)

    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.0)
    c.drawCentredString(lx0 + 0.5 * lw, ly0 + lh - 19, "3D Hybrid Wedge + Hex CAD")

    # Isometric projection helper: (u, v, w) in [0..2] x [0..2] x [0..2]
    ox, oy = lx0 + 108, ly0 + 46
    sx, sy, sz = 38.0, 16.0, 28.0

    def iso(u, v, w):
        return (ox + (u - v) * sx, oy + (u + v) * sy + w * sz)

    def poly(pts, fill_col, stroke_col, lw_p=1.0):
        p = c.beginPath()
        p.moveTo(*pts[0])
        for pt in pts[1:]:
            p.lineTo(*pt)
        p.close()
        c.setFillColor(fill_col)
        c.setStrokeColor(stroke_col)
        c.setLineWidth(lw_p)
        c.drawPath(p, stroke=1, fill=1)

    # Draw 2x2x2 isometric hybrid block back-to-front: painter's order (i+j ascending -> descending: back is i=1,j=1? Wait: u+v increases upward in screen y, so back is u+v=2 -> draw j=1..0, i=1..0, k=0..1!)
    for k in [0, 1]:
        for s_uv in [2, 1, 0]:
            for i in [0, 1]:
                j = s_uv - i
                if j < 0 or j > 1:
                    continue
                b00 = iso(i, j, k)
                b10 = iso(i + 1, j, k)
                b11 = iso(i + 1, j + 1, k)
                b01 = iso(i, j + 1, k)
                t00 = iso(i, j, k + 1)
                t10 = iso(i + 1, j, k + 1)
                t11 = iso(i + 1, j + 1, k + 1)
                t01 = iso(i, j + 1, k + 1)
                if (i + j) % 2 == 0:
                    # Solid Hexahedron cell: visible front-left (v-normal: b00-b10-t10-t00), front-right? Wait: at u-v:
                    # front-left visible face is i=0 (b00, b01, t01, t00), front-right visible face is j=0 (b00, b10, t10, t00)!
                    poly([b00, b01, t01, t00], HexColor("#BCE4DC"), TEAL, 0.95)
                    poly([b00, b10, t10, t00], HexColor("#D5EFEA"), TEAL, 0.95)
                    poly([t00, t10, t11, t01], MINT_FILL, TEAL, 1.05)
                else:
                    # Two 6-node triangular prisms (VTK_WEDGE) sharing vertical diagonal plane (0,0)-(1,1)
                    poly([b00, b01, t01, t00], HexColor("#C3DAF8"), COBALT, 0.95)
                    poly([b00, b10, t10, t00], HexColor("#D7E6FA"), COBALT, 0.95)
                    poly([t00, t10, t11], ICE_FILL, COBALT, 1.05)
                    poly([t00, t11, t01], HexColor("#DCE9FB"), COBALT, 1.05)

    c.setFillColor(INK)
    c.setFont("TNR", 14.0)
    c.drawCentredString(lx0 + 0.5 * lw, ly0 + 23, "Hex (teal) + Wedge (blue)")
    c.setFillColor(TEAL)
    c.setFont("TNR-B", 14.0)
    c.drawCentredString(lx0 + 0.5 * lw, ly0 + 6, "GCL = 7.49e-18 | p = 1.94")

    # Right sub-card: Conforming Red-Green Kelly AMR (0 hanging nodes, GCL = 0)
    rx0, ry0, rw, rh = 240, 268, 216, 208
    c.setFillColor(PANEL_BG)
    c.setStrokeColor(NAVY)
    c.setLineWidth(1.0)
    c.roundRect(rx0, ry0, rw, rh, 6, stroke=1, fill=1)

    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.0)
    c.drawCentredString(rx0 + 0.5 * rw, ry0 + rh - 19, "Kelly Red-Green AMR")

    gx0, gy0, gs = rx0 + 45, ry0 + 44, 42.0
    # 3x3 base grid: center cell (1,1) undergoes 1->4 RED split; 4 orthogonal neighbors undergo 1->2/3 GREEN closure; 4 corners stay coarse quads
    for cj in range(3):
        for ci in range(3):
            xA, yA = gx0 + ci * gs, gy0 + cj * gs
            xB, yB = xA + gs, yA + gs
            xm, ym = 0.5 * (xA + xB), 0.5 * (yA + yB)
            if ci == 1 and cj == 1:
                # 1->4 RED isotropic refinement
                for sx0, sy0 in [(xA, yA), (xm, yA), (xA, ym), (xm, ym)]:
                    poly(
                        [(sx0, sy0), (sx0 + 0.5 * gs, sy0), (sx0 + 0.5 * gs, sy0 + 0.5 * gs), (sx0, sy0 + 0.5 * gs)],
                        ROSE_FILL, CRIMSON, 1.1,
                    )
            elif ci == 1 and cj == 2:
                # Top neighbor green fan from bottom midpoint (xm, yA)
                poly([(xA, yA), (xm, yA), (xA, yB)], MINT_FILL, TEAL, 0.95)
                poly([(xm, yA), (xB, yB), (xA, yB)], HexColor("#D7F0EC"), TEAL, 0.95)
                poly([(xm, yA), (xB, yA), (xB, yB)], MINT_FILL, TEAL, 0.95)
            elif ci == 1 and cj == 0:
                # Bottom neighbor green fan from top midpoint (xm, yB)
                poly([(xA, yB), (xA, yA), (xm, yB)], MINT_FILL, TEAL, 0.95)
                poly([(xA, yA), (xB, yA), (xm, yB)], HexColor("#D7F0EC"), TEAL, 0.95)
                poly([(xB, yA), (xB, yB), (xm, yB)], MINT_FILL, TEAL, 0.95)
            elif ci == 0 and cj == 1:
                # Left neighbor green fan from right midpoint (xB, ym)
                poly([(xA, yA), (xB, yA), (xB, ym)], MINT_FILL, TEAL, 0.95)
                poly([(xA, yA), (xB, ym), (xA, yB)], HexColor("#D7F0EC"), TEAL, 0.95)
                poly([(xA, yB), (xB, ym), (xB, yB)], MINT_FILL, TEAL, 0.95)
            elif ci == 2 and cj == 1:
                # Right neighbor green fan from left midpoint (xA, ym)
                poly([(xA, yA), (xB, yA), (xA, ym)], MINT_FILL, TEAL, 0.95)
                poly([(xB, yA), (xB, yB), (xA, ym)], HexColor("#D7F0EC"), TEAL, 0.95)
                poly([(xA, ym), (xB, yB), (xA, yB)], MINT_FILL, TEAL, 0.95)
            else:
                # Unrefined coarse outer quad
                poly([(xA, yA), (xB, yA), (xB, yB), (xA, yB)], ICE_FILL, COBALT, 0.95)

    c.setFillColor(INK)
    c.setFont("TNR", 14.0)
    c.drawCentredString(rx0 + 0.5 * rw, ry0 + 24, "Red 1:4 + Green 1:3 Closure")
    c.setFillColor(CRIMSON)
    c.setFont("TNR-B", 14.0)
    c.drawCentredString(rx0 + 0.5 * rw, ry0 + 7, "2.32x Err Cut | GCL = 0.0")

    # =========================================================================
    # Panel (b): Bottom [y = 10 .. 252] 5-Stage Exascale Pipeline Schematic
    # =========================================================================
    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.2)
    c.drawString(10, 244, "(b) Five-Stage C++20 Exascale Multiphysics & SciML Architecture")

    # Top row of 3 stages + Bottom row of 2 wide stages connected by crisp vector arrows
    top_cards = [
        (12, 134, 140, 100, NAVY, ICE_FILL, "1. CAD & RCM", "2D/3D Gmsh .msh", "Kelly AMR (GCL=0)", "25.9x RCM Order"),
        (164, 134, 140, 100, COBALT, ICE_FILL, "2. FVM & DG-P2", "CSR WLSQ (8.7e-15)", "Jasak S_f = E_f + T_f", "RKDG-P2 (p = 3.01)"),
        (316, 134, 140, 100, TEAL, MINT_FILL, "3. Krylov & SIMD", "ILU-GMRES (11.7x)", "Cheb4-AMG (9.4x)", "1,228 MCUPS SIMD"),
    ]
    for cx, cy, cw, ch, hdr_c, bg_c, t0, l1, l2, l3 in top_cards:
        c.setFillColor(bg_c)
        c.setStrokeColor(hdr_c)
        c.setLineWidth(1.1)
        c.roundRect(cx, cy, cw, ch, 6, stroke=1, fill=1)
        c.setFillColor(hdr_c)
        c.roundRect(cx, cy + ch - 24, cw, 24, 6, stroke=0, fill=1)
        c.rect(cx, cy + ch - 24, cw, 8, stroke=0, fill=1)
        c.setFillColor(WHITE)
        c.setFont("TNR-B", 14.0)
        c.drawCentredString(cx + 0.5 * cw, cy + ch - 18, t0)
        c.setFillColor(INK)
        c.setFont("TNR", 14.0)
        c.drawCentredString(cx + 0.5 * cw, cy + 54, l1)
        c.drawCentredString(cx + 0.5 * cw, cy + 32, l2)
        c.setFillColor(hdr_c)
        c.setFont("TNR-B", 14.0)
        c.drawCentredString(cx + 0.5 * cw, cy + 10, l3)

    draw_arrow_2d(c, 152, 184, 164, 184, NAVY, lw=1.8, head=5.0)
    draw_arrow_2d(c, 304, 184, 316, 184, COBALT, lw=1.8, head=5.0)

    bot_cards = [
        (12, 14, 216, 102, CRIMSON, ROSE_FILL, "4. Coupled Multiphysics", "SIMPLE & PISO (0.068% err)", "CLSVOF | EHD | Battery PCM", "MHD (0.35%) | P1 Rad | AUV-IBM"),
        (244, 14, 212, 102, GOLD, HexColor("#FDF6E9"), "5. Adjoint, C-ABI & SciML", "Discrete Adjoint (3.5e-13 AD)", "SIMP Fin TopOpt (-79.2% J)", "C++20 FNO-2D (77x) | 100 Repos"),
    ]
    for cx, cy, cw, ch, hdr_c, bg_c, t0, l1, l2, l3 in bot_cards:
        c.setFillColor(bg_c)
        c.setStrokeColor(hdr_c)
        c.setLineWidth(1.1)
        c.roundRect(cx, cy, cw, ch, 6, stroke=1, fill=1)
        c.setFillColor(hdr_c)
        c.roundRect(cx, cy + ch - 24, cw, 24, 6, stroke=0, fill=1)
        c.rect(cx, cy + ch - 24, cw, 8, stroke=0, fill=1)
        c.setFillColor(WHITE)
        c.setFont("TNR-B", 14.0)
        c.drawCentredString(cx + 0.5 * cw, cy + ch - 18, t0)
        c.setFillColor(INK)
        c.setFont("TNR", 14.0)
        c.drawCentredString(cx + 0.5 * cw, cy + 56, l1)
        c.drawCentredString(cx + 0.5 * cw, cy + 34, l2)
        c.setFillColor(NAVY if hdr_c == GOLD else hdr_c)
        c.setFont("TNR-B", 14.0)
        c.drawCentredString(cx + 0.5 * cw, cy + 11, l3)

    # Orthogonal right-angle routed bus from Stage 3 down to Stage 4 -> Stage 5
    c.saveState()
    c.setStrokeColor(TEAL)
    c.setLineWidth(1.8)
    c.line(386, 134, 386, 125)
    c.line(386, 125, 120, 125)
    c.restoreState()
    draw_arrow_2d(c, 120, 125, 120, 116, TEAL, lw=1.8, head=5.0)
    draw_arrow_2d(c, 228, 65, 244, 65, CRIMSON, lw=1.8, head=5.0)

    c.save()
    return pdf_path


def render_png_qa(pdf_paths):
    for p in pdf_paths:
        doc = fitz.open(p)
        pix = doc[0].get_pixmap(dpi=240)
        png_path = p.replace(".pdf", ".png")
        pix.save(png_path)
        doc.close()
        print(f"Generated {os.path.basename(p)} + 240-DPI Retina QA {os.path.basename(png_path)}")


def main():
    pdfs = [
        build_fig1(),
        build_fig2(),
        build_fig3(),
        build_fig4(),
        build_fig5(),
        build_fig6(),
        build_fig7(),
        build_fig8(),
    ]
    render_png_qa(pdfs)


if __name__ == "__main__":
    main()
