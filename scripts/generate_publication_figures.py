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


def render_png_qa(pdf_paths):
    for p in pdf_paths:
        doc = fitz.open(p)
        pix = doc[0].get_pixmap(dpi=180)
        png_path = p.replace(".pdf", ".png")
        pix.save(png_path)
        doc.close()
        print(f"Generated {os.path.basename(p)} + 180-DPI QA {os.path.basename(png_path)}")


def main():
    pdfs = [build_fig1(), build_fig2(), build_fig3(), build_fig4()]
    render_png_qa(pdfs)


if __name__ == "__main__":
    main()
