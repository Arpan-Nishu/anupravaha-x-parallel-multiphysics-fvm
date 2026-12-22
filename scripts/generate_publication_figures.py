#!/usr/bin/env python3
"""
Generate 8 publication-grade 468.0 pt (6.50 in) vector PDF figures plus the
1080 x 500 pt native vector Graphical Abstract in >= 14.0 pt Times New Roman
using the unified Arctic-Slate & Royal Academic Palette (strictly zero #000000
pure black and zero raw ASCII code syntax), followed by 240-DPI PNG rendering.
"""

import csv
import math
import os
import shutil
import fitz  # PyMuPDF
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RESULTS_DIR = os.path.join(ROOT, "results")
FIGURES_DIR = os.path.join(ROOT, "figures")

FONT_DIR = "/System/Library/Fonts/Supplemental"
pdfmetrics.registerFont(TTFont("TNR", os.path.join(FONT_DIR, "Times New Roman.ttf")))
pdfmetrics.registerFont(TTFont("TNR-B", os.path.join(FONT_DIR, "Times New Roman Bold.ttf")))

# Unified Arctic-Slate & Royal Academic Palette (strictly zero #000000 pure black, zero muddy ochre)
NAVY = HexColor("#1B365D")
INK = HexColor("#183153")
COBALT = HexColor("#1D5AA6")
SKY = HexColor("#3B82F6")
CRIMSON = HexColor("#A62639")
ROSE = HexColor("#D6455D")
TEAL = HexColor("#0D7A68")
EMERALD = HexColor("#14A088")
SLATE = HexColor("#475569")
STEEL = HexColor("#64748B")
HAIR = HexColor("#CBD5E1")
GRID = HexColor("#D5E0EC")
PANEL_BG = HexColor("#F4F7FB")
ICE_FILL = HexColor("#E8F0FC")
MINT_FILL = HexColor("#E6F5F1")
ROSE_FILL = HexColor("#FDEEEF")
SLATE_FILL = HexColor("#EEF2F6")
WHITE = HexColor("#FFFFFF")


def read_csv(name):
    with open(os.path.join(RESULTS_DIR, name), "r", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def init_canvas(pdf_path, width=468.0, height=504.0, bg=WHITE):
    os.makedirs(FIGURES_DIR, exist_ok=True)
    c = canvas.Canvas(pdf_path, pagesize=(width, height))
    c.setFillColor(bg)
    c.rect(0, 0, width, height, stroke=0, fill=1)
    c.setStrokeColor(NAVY)
    c.setFillColor(INK)
    return c


def draw_tokens(c, x, y, tokens, font="TNR-B", size=14.0, color=NAVY):
    """Draw mathematical tokens [(text, dy), ...] at >= 14.0 pt without raw _ or ^."""
    c.setFillColor(color)
    c.setFont(font, size)
    cx = x
    for txt, dy in tokens:
        c.drawString(cx, y + dy, txt)
        cx += c.stringWidth(txt, font, size)
    return cx


def tokens_width(c, tokens, font="TNR-B", size=14.0):
    return sum(c.stringWidth(txt, font, size) for txt, _ in tokens)


def draw_tokens_centred(c, cx, y, tokens, font="TNR-B", size=14.0, color=NAVY):
    w = tokens_width(c, tokens, font, size)
    draw_tokens(c, cx - 0.5 * w, y, tokens, font=font, size=size, color=color)


def draw_exp10_right(c, x_right, y, exp_int, font="TNR", size=14.0, color=INK):
    """Draw right-aligned 10^exp tick label with >= 14.0 pt native glyphs."""
    base = "10"
    sup = f"\u2212{abs(exp_int)}" if exp_int < 0 else str(exp_int)
    wb = c.stringWidth(base, font, size)
    ws = c.stringWidth(sup, font, size)
    c.setFillColor(color)
    c.setFont(font, size)
    c.drawString(x_right - wb - ws - 0.5, y, base)
    c.drawString(x_right - ws, y + 3.6, sup)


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
        c.setLineWidth(1.2)
        c.line(x_ref, y0, x_ref, y0 + h_bar)
    else:
        c.saveState()
        p = c.beginPath()
        p.rect(x0, y0, x_val - x0, h_bar)
        c.clipPath(p, stroke=0, fill=0)
        c.linearGradient(x0, y0, x_val, y0, (base_c1, base_c2), extend=True)
        c.restoreState()

    c.setStrokeColor(NAVY)
    c.setLineWidth(0.75)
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

    sx0, sy0, sw, sh = 216, 286, 240, 184
    c.setFillColor(PANEL_BG)
    c.setStrokeColor(NAVY)
    c.setLineWidth(1.0)
    c.rect(sx0, sy0, sw, sh, stroke=1, fill=1)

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
    draw_tokens(c, Sf_end[0] + 5, Sf_end[1] - 6, [("S", 0), ("f", -2.2)], "TNR-B", 14.0, NAVY)
    draw_tokens(c, Ef_end[0] - 30, Ef_end[1] + 8, [("E", 0), ("f", -2.2)], "TNR-B", 14.0, TEAL)
    draw_tokens(c, Ef_end[0] + 10, (Ef_end[1] + Sf_end[1]) * 0.5 - 4, [("T", 0), ("f", -2.2)], "TNR-B", 14.0, CRIMSON)

    draw_tokens(
        c,
        226,
        446,
        [("S", 0), ("f", -2.2), (" = E", 0), ("f", -2.2), (" + T", 0), ("f", -2.2), ("  (Jasak, 1996)", 0)],
        "TNR",
        14.0,
        INK,
    )
    c.setFont("TNR", 14.0)
    c.setFillColor(INK)
    c.drawString(226, 296, "Triangles (blue) + Quads (teal)")

    # --- Panel (b): Bottom [y = 48 .. 240] Log-Log MMS Convergence ---
    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.5)
    c.drawString(12, 256, "(b) MMS Spatial Order-of-Accuracy Verification (216 to 13,824 Cells)")

    ax_l, ax_b, ax_r, ax_t = 76, 48, 448, 240
    ax_w, ax_h = ax_r - ax_l, ax_t - ax_b
    c.setFillColor(PANEL_BG)
    c.setStrokeColor(NAVY)
    c.setLineWidth(1.0)
    c.rect(ax_l, ax_b, ax_w, ax_h, stroke=1, fill=1)

    lx_min, lx_max = -2.2, -1.0
    ly_min, ly_max = -5.0, -1.0

    def map_pt(h_val, err_val):
        lx = math.log10(max(h_val, 1e-12))
        ly = math.log10(max(err_val, 1e-12))
        px = ax_l + (lx - lx_min) / (lx_max - lx_min) * ax_w
        py = ax_b + (ly - ly_min) / (ly_max - ly_min) * ax_h
        return px, py

    for ly_tick in [-5, -4, -3, -2, -1]:
        py = ax_b + (ly_tick - ly_min) / (ly_max - ly_min) * ax_h
        c.setStrokeColor(GRID)
        c.setLineWidth(0.6)
        c.line(ax_l, py, ax_r, py)
        draw_exp10_right(c, ax_l - 6, py - 5, ly_tick, "TNR", 14.0, INK)

    c.setFont("TNR", 14.0)
    for h_tick, lbl in [(0.01, "0.01"), (0.02, "0.02"), (0.04, "0.04"), (0.08, "0.08")]:
        px, _ = map_pt(h_tick, 1e-3)
        c.setStrokeColor(GRID)
        c.setLineWidth(0.6)
        c.line(px, ax_b, px, ax_t)
        c.setFillColor(INK)
        c.drawCentredString(px, ax_b - 17, lbl)

    p_ref1 = map_pt(0.070, 1.4e-3)
    p_ref2 = map_pt(0.0085, 1.4e-3 * (0.0085 / 0.070) ** 2)
    c.setDash(5, 3)
    c.setStrokeColor(SLATE)
    c.setLineWidth(1.6)
    c.line(p_ref1[0], p_ref1[1], p_ref2[0], p_ref2[1])
    c.setDash()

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

    pts_c = [map_pt(float(r["h"]), float(r["l2_error"])) for r in corr]
    c.setStrokeColor(TEAL)
    c.setLineWidth(2.2)
    for k in range(len(pts_c) - 1):
        c.line(pts_c[k][0], pts_c[k][1], pts_c[k + 1][0], pts_c[k + 1][1])
    for px, py in pts_c:
        c.setFillColor(TEAL)
        c.circle(px, py, 3.6, stroke=0, fill=1)

    p_fine = float(corr[-1]["order_l2"])
    c.setFont("TNR-B", 14.0)
    c.setFillColor(CRIMSON)
    c.drawString(ax_l + 14, ax_t - 24, "Uncorrected FVM (stagnates)")
    c.setFillColor(TEAL)
    c.drawString(ax_l + 14, ax_b + 82, f"Corrected FVM (slope p = {p_fine:.2f})")
    c.setFillColor(SLATE)
    c.drawRightString(ax_r - 10, ax_b + 12, "Reference O(h\u00b2) slope = 2.00")

    c.setStrokeColor(NAVY)
    c.setLineWidth(1.0)
    c.rect(ax_l, ax_b, ax_w, ax_h, stroke=1, fill=0)

    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.0)
    c.drawCentredString((ax_l + ax_r) * 0.5, 11, "Characteristic Hybrid Cell Scale h (m)")
    c.saveState()
    c.translate(18, (ax_b + ax_t) * 0.5)
    c.rotate(90)
    draw_tokens_centred(c, 0, 0, [("Volume-Weighted L", 0), ("2", -2.2), (" Error", 0)], "TNR-B", 14.0, NAVY)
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

    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.5)
    c.drawString(12, 486, "(a) Rhie\u2013Chow SIMPLE vs. Ghia et al. (1982) Cavity u(0.5, y)")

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
            lbl = f"\u2212{abs(ut):.1f}" if ut < 0 else f"{ut:.1f}"
            c.drawCentredString(px, ax_b - 17, lbl)

    for yt in [0.0, 0.25, 0.50, 0.75, 1.0]:
        _, py = map_u(0.0, yt)
        c.setStrokeColor(GRID)
        c.setLineWidth(0.6)
        c.line(ax_l, py, ax_r, py)
        c.setFillColor(INK)
        c.drawRightString(ax_l - 6, py - 5, f"{yt:.2f}")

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
    c.drawString(ax_l + 148, ax_b + 46, "Re = 100: FVM curve, Ghia (\u25cb)")
    c.setFillColor(CRIMSON)
    c.drawString(ax_l + 148, ax_b + 22, "Re = 400: FVM curve, Ghia (\u25a1)")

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

    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.5)
    c.drawString(12, 222, "(b) De & Dalal (2006) Heated Square Cylinder Natural Convection")

    bx_l, bx_b, bx_r, bx_t = 98, 50, 384, 198
    bx_w, bx_h = bx_r - bx_l, bx_t - bx_b
    c.setFillColor(PANEL_BG)
    c.setStrokeColor(NAVY)
    c.setLineWidth(1.0)
    c.rect(bx_l, bx_b, bx_w, bx_h, stroke=1, fill=1)

    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.0)
    c.drawRightString(458, bx_t + 4, "Mean Nu")

    nu_max = 10.5
    nu_ref = float(nc_rows[0]["nu_hot"])
    x_ref = bx_l + (nu_ref / nu_max) * bx_w

    c.setFont("TNR", 14.0)
    for nut in [0, 2, 4, 6, 8, 10]:
        px = bx_l + (nut / nu_max) * bx_w
        c.setStrokeColor(GRID)
        c.setLineWidth(0.6)
        c.line(px, bx_b, px, bx_t)
        c.setFillColor(INK)
        c.drawCentredString(px, bx_b - 17, f"{nut}")

    ra_exps = [3, 4, 5]
    y_centers = [168, 124, 80]
    bar_h = 26.0
    for idx, r in enumerate(nc_rows):
        nu_val = float(r["nu_hot"])
        x_val = bx_l + (nu_val / nu_max) * bx_w
        y0 = y_centers[idx] - 0.5 * bar_h
        draw_split_bar(c, bx_l, y0, bar_h, x_val, x_ref, NAVY, SKY, EMERALD, TEAL)
        toks = [("Ra = 10", 0), (str(ra_exps[idx]), 3.6)]
        w_tok = tokens_width(c, toks, "TNR-B", 14.0)
        draw_tokens(c, bx_l - 8 - w_tok, y_centers[idx] - 5, toks, "TNR-B", 14.0, INK)
        c.setFillColor(NAVY)
        c.setFont("TNR-B", 14.0)
        c.drawRightString(458, y_centers[idx] - 5, f"{nu_val:.2f}")

    c.setDash(4, 3)
    c.setStrokeColor(SLATE)
    c.setLineWidth(1.5)
    c.line(x_ref, bx_b, x_ref, bx_t)
    c.setDash()
    c.setFillColor(SLATE)
    c.setFont("TNR-B", 14.0)
    c.drawString(x_ref + 6, bx_t - 18, "Conduction ref.")

    c.setStrokeColor(NAVY)
    c.setLineWidth(1.0)
    c.rect(bx_l, bx_b, bx_w, bx_h, stroke=1, fill=0)
    c.setFillColor(NAVY)
    c.drawCentredString((bx_l + bx_r) * 0.5, 12, "Cylinder Surface-Averaged Nusselt Number")

    c.save()
    return pdf_path


# =============================================================================
# Figure 3: Taylor (1966) Leaky-Dielectric EHD & Battery-PCM Cooling
# =============================================================================
def build_fig3():
    ehd_curves = read_csv("ehd_deformation_curves.csv")
    bat_rows = read_csv("battery_pcm_history.csv")

    W, H = 468.0, 504.0
    pdf_path = os.path.join(FIGURES_DIR, "fig3_ehd_and_battery_pcm_multiphysics.pdf")
    c = init_canvas(pdf_path, W, H)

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
        lbl = f"\u2212{abs(dt):.2f}" if dt < -1e-9 else f"{dt:.2f}"
        c.drawRightString(ax_l - 6, py - 5, lbl)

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
    c.drawString(ax_l + 12, ax_t - 22, "Prolate (R = 5, S = 2): Taylor & FVM (\u25cb)")
    c.setFillColor(CRIMSON)
    c.drawString(ax_l + 12, ax_b + 12, "Oblate (R = 0.2, S = 2): Taylor & FVM (\u25a1)")

    c.setStrokeColor(NAVY)
    c.setLineWidth(1.0)
    c.rect(ax_l, ax_b, ax_w, ax_h, stroke=1, fill=0)
    draw_tokens_centred(c, (ax_l + ax_r) * 0.5, 250, [("Electric Capillary Number Ca", 0), ("E", -2.2)], "TNR-B", 14.0, NAVY)
    c.saveState()
    c.translate(18, (ax_b + ax_t) * 0.5)
    c.rotate(90)
    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.0)
    c.drawCentredString(0, 0, "Deformation Parameter D")
    c.restoreState()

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

    _, py_m = map_bat(0.0, 302.15)
    if bx_b < py_m < bx_t:
        c.setDash(5, 3)
        c.setStrokeColor(SLATE)
        c.setLineWidth(1.4)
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
    c.drawString(bx_l + 148, bx_b + 12, f"Hybrid PCM + Liquid ({float(hyb[-1]['peak_temp_K']):.1f} K)")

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

    ncells = int(sc_rows[0]["num_cells"])
    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.5)
    c.drawString(12, 484, f"(a) C++20 Multi-Core Parallel Speedup ({ncells:,} Hybrid Cells)")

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
            c.drawCentredString(px, bx_b - 17, f"{st}\u00d7")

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
        c.drawRightString(458, y_pos[idx] - 5, f"{sp:.2f}\u00d7 | {mcups:.0f}")

    c.setDash(4, 3)
    c.setStrokeColor(SLATE)
    c.setLineWidth(1.4)
    c.line(x_ref, bx_b, x_ref, bx_t)
    c.setDash()

    c.setStrokeColor(NAVY)
    c.setLineWidth(1.0)
    c.rect(bx_l, bx_b, bx_w, bx_h, stroke=1, fill=0)
    c.setFillColor(NAVY)
    c.drawCentredString((bx_l + bx_r) * 0.5, 250, "Strong-Scaling Speedup S(P) = T(1) / T(P)")

    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.5)
    c.drawString(12, 224, "(b) Subdomain RCB Partitioning, Halo Sync & Solver Pipeline")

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

    c.setStrokeColor(COBALT)
    c.setLineWidth(2.2)
    c.line(px0 + 82, py0 + 138, px0 + 102, py0 + 138)
    c.line(px0 + 82, py0 + 52, px0 + 102, py0 + 52)
    c.line(px0 + 49, py0 + 84, px0 + 49, py0 + 106)
    c.line(px0 + 135, py0 + 84, px0 + 135, py0 + 106)

    rx0, rw = 212, 244
    stages = [
        (170, ICE_FILL, NAVY, "1. Hybrid Tri+Quad Mesh & GCL"),
        (122, MINT_FILL, TEAL, "2. CSR Pre-Inverted WLSQ Gradients"),
        (74, PANEL_BG, COBALT, "3. Rhie\u2013Chow SIMPLE & Krylov"),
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
# Figure 5: ILU(0)-GMRES(25) 11.74x Convergence & Unsteady PISO Decay
# =============================================================================
def build_fig5():
    gm_rows = read_csv("v6_gmres_history.csv")
    pi_rows = read_csv("v6_piso_history.csv")

    W, H = 468.0, 504.0
    pdf_path = os.path.join(FIGURES_DIR, "fig5_v6_gmres_piso_cht_3d_benchmarks.pdf")
    c = init_canvas(pdf_path, W, H)

    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.2)
    c.drawString(12, 484, "(a) High-P\u00e9clet Skewed FVM: ILU(0)-GMRES vs. Jacobi-GMRES")

    px0, py0, pw, ph = 72, 294, 378, 174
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
        c.setStrokeColor(GRID)
        c.line(px0, yy, px0 + pw, yy)
        draw_exp10_right(c, px0 - 6, yy - 5, exp_v, "TNR", 14.0, INK)

    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.0)
    c.drawCentredString(px0 + 0.5 * pw, py0 - 34, "Krylov Subspace Iteration k")
    c.saveState()
    c.translate(16, py0 + 0.5 * ph)
    c.rotate(90)
    draw_tokens_centred(c, 0, 0, [("Relative Residual ||r", 0), ("k", -2.2), ("|| / ||b||", 0)], "TNR-B", 14.0, NAVY)
    c.restoreState()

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
    c.drawString(px0 + 130, py0 + 122, "Jacobi-GMRES (317 iterations)")
    c.setFillColor(TEAL)
    c.drawString(px0 + 34, py0 + 20, "ILU(0)-GMRES (27 iterations, 11.74\u00d7)")

    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.2)
    c.drawString(12, 232, "(b) Two-Stage Unsteady PISO: Confined Taylor\u2013Green Vortex Decay")

    bx0, by0, bw, bh = 72, 46, 378, 172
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

    c.setStrokeColor(CRIMSON)
    c.setFillColor(WHITE)
    c.setLineWidth(1.6)
    for idx, r in enumerate(pi_rows):
        if idx % 4 == 0:
            xx, yy = map_b(float(r["time_s"]), float(r["ke_sim"]))
            c.circle(xx, yy, 3.6, stroke=1, fill=1)

    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.0)
    c.drawString(bx0 + 98, by0 + 132, "Analytical Decay: 0.25 exp(\u22124\u03c0\u00b2\u03bdt)")
    c.setFillColor(CRIMSON)
    c.drawString(bx0 + 26, by0 + 20, "Two-Stage PISO (\u25cb): 0.068% error, Zero Outer Loops")

    c.save()
    return pdf_path


# =============================================================================
# Figure 6: CLSVOF Young-Laplace Jump & Discrete-Adjoint Fin Optimization
# =============================================================================
def build_fig6():
    cls_rows = read_csv("v7_clsvof_radii.csv")
    top_rows = read_csv("v7_topopt_history.csv")

    W, H = 468.0, 504.0
    pdf_path = os.path.join(FIGURES_DIR, "fig6_v7_clsvof_auv_ibm_adjoint_topopt.pdf")
    c = init_canvas(pdf_path, W, H)

    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.2)
    c.drawString(12, 484, "(a) Balanced-Force CLSVOF: Young\u2013Laplace Capillary Jump")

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
    c.drawCentredString(0, 0, "Capillary Jump \u0394p (Pa)")
    c.restoreState()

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
    c.drawString(px0 + 88, py0 + 138, "Analytical Young\u2013Laplace: \u0394p = \u03c3 / R")
    c.setFillColor(TEAL)
    c.drawString(px0 + 88, py0 + 112, "CLSVOF (\u25cb): 2.00% error, Mass Conserved")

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
    draw_tokens_centred(c, 0, 0, [("Normalized Compliance J / J", 0), ("0", -2.2)], "TNR-B", 14.0, NAVY)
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
    c.drawRightString(bx0 + bw - 12, by0 + 120, "\u221279.2% Thermal Compliance Drop (40% Copper)")
    c.setFillColor(TEAL)
    c.drawString(bx0 + 66, by0 + 48, "Paired with \u221267.5% Micro-AUV IBM Hull Drag")

    c.save()
    return pdf_path


# =============================================================================
# Figure 7: MHD Hartmann Lorentz Profiles & 3rd-Order Modal RKDG-P2
# =============================================================================
def build_fig7():
    mhd_rows = read_csv("v8_mhd_hartmann_profiles.csv")
    dg_rows = read_csv("v8_dg_p2_convergence.csv")

    W, H = 468.0, 504.0
    pdf_path = os.path.join(FIGURES_DIR, "fig7_v8_mhd_hartmann_and_dg_p2_amr.pdf")
    c = init_canvas(pdf_path, W, H)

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
    draw_tokens_centred(c, 0, 0, [("Normalized Velocity u(y) / u", 0), ("max", -2.2)], "TNR-B", 14.0, NAVY)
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

    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.2)
    c.drawString(12, 232, "(b) Third-Order Modal Legendre RKDG-P2 vs. First-Order FVM")

    bx0, by0, bw, bh = 74, 46, 376, 172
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
        c.setStrokeColor(GRID)
        c.line(bx0, yy, bx0 + bw, yy)
        draw_exp10_right(c, bx0 - 6, yy - 5, exp_v, "TNR", 14.0, INK)

    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.0)
    c.drawCentredString(bx0 + 0.5 * bw, by0 - 34, "Mesh Resolution N (Elements)")
    c.saveState()
    c.translate(16, by0 + 0.5 * bh)
    c.rotate(90)
    draw_tokens_centred(c, 0, 0, [("Periodic L", 0), ("2", -2.2), (" Error", 0)], "TNR-B", 14.0, NAVY)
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
    c.drawString(bx0 + 104, by0 + 132, "First-Order Upwind FVM, O(h)")
    c.setFillColor(TEAL)
    c.drawString(bx0 + 58, by0 + 78, "Modal RKDG-P2 (p = 3.01, 9,337\u00d7 lower error)")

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


def draw_iso_wedge_hex_block(c, ox, oy, sx=38.0, sy=16.0, sz=28.0):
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
                    poly([b00, b01, t01, t00], HexColor("#BCE4DC"), TEAL, 0.95)
                    poly([b00, b10, t10, t00], HexColor("#D5EFEA"), TEAL, 0.95)
                    poly([t00, t10, t11, t01], MINT_FILL, TEAL, 1.05)
                else:
                    poly([b00, b01, t01, t00], HexColor("#C3DAF8"), COBALT, 0.95)
                    poly([b00, b10, t10, t00], HexColor("#D7E6FA"), COBALT, 0.95)
                    poly([t00, t10, t11], ICE_FILL, COBALT, 1.05)
                    poly([t00, t11, t01], HexColor("#DCE9FB"), COBALT, 1.05)


def build_fig8():
    W, H = 468.0, 504.0
    pdf_path = os.path.join(FIGURES_DIR, "fig8_exascale_architecture_3d_cad_amr_pipeline.pdf")
    c = init_canvas(pdf_path, W, H)

    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.2)
    c.drawString(10, 484, "(a) 3D Wedge+Hex CAD Polyhedra & Conforming Red-Green Kelly AMR")

    lx0, ly0, lw, lh = 12, 268, 216, 208
    c.setFillColor(PANEL_BG)
    c.setStrokeColor(NAVY)
    c.setLineWidth(1.0)
    c.roundRect(lx0, ly0, lw, lh, 6, stroke=1, fill=1)

    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.0)
    c.drawCentredString(lx0 + 0.5 * lw, ly0 + lh - 19, "3D Hybrid Wedge + Hex CAD")

    draw_iso_wedge_hex_block(c, lx0 + 108, ly0 + 46, sx=38.0, sy=16.0, sz=28.0)

    c.setFillColor(INK)
    c.setFont("TNR", 14.0)
    c.drawCentredString(lx0 + 0.5 * lw, ly0 + 23, "Hex (teal) + Wedge (blue)")
    c.setFillColor(TEAL)
    c.setFont("TNR-B", 14.0)
    c.drawCentredString(lx0 + 0.5 * lw, ly0 + 6, "GCL < 10\u207b\u00b9\u2077" if False else "3D MMS Order p = 1.94")

    rx0, ry0, rw, rh = 240, 268, 216, 208
    c.setFillColor(PANEL_BG)
    c.setStrokeColor(NAVY)
    c.setLineWidth(1.0)
    c.roundRect(rx0, ry0, rw, rh, 6, stroke=1, fill=1)

    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.0)
    c.drawCentredString(rx0 + 0.5 * rw, ry0 + rh - 19, "Kelly Red-Green AMR")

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

    gx0, gy0, gs = rx0 + 45, ry0 + 44, 42.0
    for cj in range(3):
        for ci in range(3):
            xA, yA = gx0 + ci * gs, gy0 + cj * gs
            xB, yB = xA + gs, yA + gs
            xm, ym = 0.5 * (xA + xB), 0.5 * (yA + yB)
            if ci == 1 and cj == 1:
                for sx0, sy0 in [(xA, yA), (xm, yA), (xA, ym), (xm, ym)]:
                    poly(
                        [(sx0, sy0), (sx0 + 0.5 * gs, sy0), (sx0 + 0.5 * gs, sy0 + 0.5 * gs), (sx0, sy0 + 0.5 * gs)],
                        ROSE_FILL, CRIMSON, 1.1,
                    )
            elif ci == 1 and cj == 2:
                poly([(xA, yA), (xm, yA), (xA, yB)], MINT_FILL, TEAL, 0.95)
                poly([(xm, yA), (xB, yB), (xA, yB)], HexColor("#D7F0EC"), TEAL, 0.95)
                poly([(xm, yA), (xB, yA), (xB, yB)], MINT_FILL, TEAL, 0.95)
            elif ci == 1 and cj == 0:
                poly([(xA, yB), (xA, yA), (xm, yB)], MINT_FILL, TEAL, 0.95)
                poly([(xA, yA), (xB, yA), (xm, yB)], HexColor("#D7F0EC"), TEAL, 0.95)
                poly([(xB, yA), (xB, yB), (xm, yB)], MINT_FILL, TEAL, 0.95)
            elif ci == 0 and cj == 1:
                poly([(xA, yA), (xB, yA), (xB, ym)], MINT_FILL, TEAL, 0.95)
                poly([(xA, yA), (xB, ym), (xA, yB)], HexColor("#D7F0EC"), TEAL, 0.95)
                poly([(xA, yB), (xB, ym), (xB, yB)], MINT_FILL, TEAL, 0.95)
            elif ci == 2 and cj == 1:
                poly([(xA, yA), (xB, yA), (xA, ym)], MINT_FILL, TEAL, 0.95)
                poly([(xB, yA), (xB, yB), (xA, ym)], HexColor("#D7F0EC"), TEAL, 0.95)
                poly([(xA, ym), (xB, yB), (xA, yB)], MINT_FILL, TEAL, 0.95)
            else:
                poly([(xA, yA), (xB, yA), (xB, yB), (xA, yB)], ICE_FILL, COBALT, 0.95)

    c.setFillColor(INK)
    c.setFont("TNR", 14.0)
    c.drawCentredString(rx0 + 0.5 * rw, ry0 + 24, "Red 1:4 + Green 1:3 Closure")
    c.setFillColor(CRIMSON)
    c.setFont("TNR-B", 14.0)
    c.drawCentredString(rx0 + 0.5 * rw, ry0 + 7, "2.32\u00d7 Lower Error | GCL = 0")

    c.setFillColor(NAVY)
    c.setFont("TNR-B", 14.2)
    c.drawString(10, 244, "(b) Five-Stage C++20 Unstructured Multiphysics & Adjoint Pipeline")

    top_cards = [
        (12, 134, 140, 100, NAVY, ICE_FILL, "1. CAD & RCM", "2D/3D Gmsh Meshes", "Kelly AMR (GCL = 0)", "25.9\u00d7 RCM Order"),
        (164, 134, 140, 100, COBALT, ICE_FILL, "2. FVM & DG-P2", "Pre-Inverted WLSQ", "Over-Relaxed Flux", "RKDG-P2 (p = 3.01)"),
        (316, 134, 140, 100, TEAL, MINT_FILL, "3. Krylov & SIMD", "ILU-GMRES (11.7\u00d7)", "Cheb-AMG (9.39\u00d7)", "1,228 MCUPS SIMD"),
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
        (12, 14, 216, 102, CRIMSON, ROSE_FILL, "4. Coupled Multiphysics", "SIMPLE & PISO (0.068% err)", "CLSVOF | EHD | Battery PCM", None),
        (244, 14, 212, 102, SLATE, SLATE_FILL, "5. Adjoint, C-ABI & FNO", "Discrete Adjoint Sensitivity", "Fin Optimization (\u221279.2%)", "C++20 FNO-2D (77\u00d7) | 100 Solvers"),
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
        if l3 is not None:
            c.setFillColor(NAVY if hdr_c == SLATE else hdr_c)
            c.setFont("TNR-B", 14.0)
            c.drawCentredString(cx + 0.5 * cw, cy + 11, l3)
        else:
            draw_tokens_centred(
                c,
                cx + 0.5 * cw,
                cy + 11,
                [("MHD (0.35%) | P", 0), ("1", -2.2), (" Rad | AUV-IBM", 0)],
                font="TNR-B",
                size=14.0,
                color=CRIMSON,
            )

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


# =============================================================================
# System Overview Diagram / Graphical Abstract (1080 x 500 pt, >= 16.5-32 pt TNR)
# =============================================================================
def build_graphical_abstract():
    bat_rows = read_csv("battery_pcm_history.csv")
    dry = [r for r in bat_rows if r["mode"] == "DrySensibleAir"]
    hyb = [r for r in bat_rows if r["mode"] == "HybridPCMLiquid"]

    W, H = 1080.0, 500.0
    pdf_path = os.path.join(FIGURES_DIR, "Graphical_Abstract.pdf")
    c = init_canvas(pdf_path, W, H, bg=PANEL_BG)

    # Clean Editorial Header (plain author names & affiliations only)
    c.setFillColor(NAVY)
    c.setFont("TNR-B", 24.0)
    c.drawString(36, H - 44, "Two- and Three-Dimensional C++20 Hybrid-Unstructured Multiphysics Solver")
    c.setFillColor(SLATE)
    c.setFont("TNR", 17.5)
    c.drawString(
        36,
        H - 72,
        "Arpan Nishu (Biosciences & Bioengineering, IIT Guwahati)  \u00b7  Nanda Kishore (Chemical Engineering, IIT Guwahati)",
    )
    c.setStrokeColor(HAIR)
    c.setLineWidth(1.2)
    c.line(36, H - 88, W - 36, H - 88)

    cw, ch = 320.0, 368.0
    cy = 24.0
    xs = [36.0, 380.0, 724.0]

    for idx, x in enumerate(xs):
        c.setFillColor(WHITE)
        c.setStrokeColor(HAIR)
        c.setLineWidth(1.3)
        c.roundRect(x, cy, cw, ch, 12, stroke=1, fill=1)
        if idx < 2:
            mx = x + cw + 6
            my = cy + ch * 0.52
            c.setStrokeColor(COBALT)
            c.setLineWidth(2.4)
            c.line(mx, my, mx + 12, my)
            pa = c.beginPath()
            pa.moveTo(mx + 10, my + 5)
            pa.lineTo(mx + 18, my)
            pa.lineTo(mx + 10, my - 5)
            c.drawPath(pa, stroke=1, fill=0)

    # --- CARD 1: Hybrid Mesh & Krylov Core ---
    x1 = xs[0]
    c.setFillColor(NAVY)
    c.setFont("TNR-B", 21.0)
    c.drawString(x1 + 22, cy + ch - 42, "1. Hybrid Mesh & Krylov")
    c.setStrokeColor(HAIR)
    c.line(x1 + 22, cy + ch - 58, x1 + cw - 22, cy + ch - 58)

    c.setFillColor(TEAL)
    c.setFont("TNR-B", 33.0)
    c.drawString(x1 + 22, cy + ch - 110, "1,228 MCUPS")
    c.setFillColor(SLATE)
    c.setFont("TNR", 17.0)
    c.drawString(x1 + 22, cy + ch - 134, "ARM64 NEON & Metal  \u00b7  25.9\u00d7 RCM")

    bars_1 = [
        ("ILU(0)-GMRES", 11.74, TEAL),
        ("Chebyshev-AMG", 9.39, COBALT),
        ("Galerkin AMG", 7.63, NAVY),
    ]
    by = cy + 168
    for lbl, val, col in bars_1:
        c.setFillColor(INK)
        c.setFont("TNR", 17.0)
        c.drawString(x1 + 22, by, lbl)
        bw = (val / 12.8) * 102.0
        c.setFillColor(col)
        c.roundRect(x1 + 150, by - 3, bw, 16, 4, stroke=0, fill=1)
        c.setFont("TNR-B", 16.5)
        c.drawRightString(x1 + cw - 18, by, f"{val:.1f}\u00d7")
        by -= 36

    c.setStrokeColor(HAIR)
    c.line(x1 + 22, cy + 62, x1 + cw - 22, cy + 62)
    c.setFillColor(NAVY)
    c.setFont("TNR-B", 17.5)
    c.drawString(x1 + 22, cy + 35, "RKDG-P2: p = 3.01 (9,337\u00d7)")
    c.setFillColor(SLATE)
    c.setFont("TNR", 16.5)
    c.drawString(x1 + 22, cy + 12, "2D MMS p = 1.97  \u00b7  3D p = 1.94")

    # --- CARD 2: Coupled Multiphysics Solvers ---
    x2 = xs[1]
    c.setFillColor(NAVY)
    c.setFont("TNR-B", 21.0)
    c.drawString(x2 + 22, cy + ch - 42, "2. Coupled Multiphysics")
    c.setStrokeColor(HAIR)
    c.line(x2 + 22, cy + ch - 58, x2 + cw - 22, cy + ch - 58)

    gx0, gy0, gw, gh = x2 + 22, cy + 152, cw - 44, 134.0
    c.setFillColor(PANEL_BG)
    c.roundRect(gx0, gy0, gw, gh, 8, stroke=0, fill=1)

    t_max_s = max(float(r["time_s"]) for r in dry)
    tmin_k, tmax_k = 297.5, 315.5

    def map_ga(ts, tk):
        px = gx0 + 12 + (ts / t_max_s) * (gw - 24)
        py = gy0 + 18 + ((tk - tmin_k) / (tmax_k - tmin_k)) * (gh - 34)
        return px, py

    _, y_liq = map_ga(0.0, 302.15)
    c.saveState()
    c.setStrokeColor(SLATE)
    c.setLineWidth(1.5)
    c.setDash(5, 4)
    c.line(gx0 + 10, y_liq, gx0 + gw - 10, y_liq)
    c.restoreState()

    p_dry = c.beginPath()
    p_hyb = c.beginPath()
    for k, (rd, rh_r) in enumerate(zip(dry, hyb)):
        xd, yd = map_ga(float(rd["time_s"]), float(rd["peak_temp_K"]))
        xh, yh = map_ga(float(rh_r["time_s"]), float(rh_r["peak_temp_K"]))
        if k == 0:
            p_dry.moveTo(xd, yd)
            p_hyb.moveTo(xh, yh)
        else:
            p_dry.lineTo(xd, yd)
            p_hyb.lineTo(xh, yh)
    c.saveState()
    c.setStrokeColor(CRIMSON)
    c.setLineWidth(2.3)
    c.setDash(5, 3)
    c.drawPath(p_dry, stroke=1, fill=0)
    c.restoreState()
    c.setStrokeColor(TEAL)
    c.setLineWidth(3.0)
    c.drawPath(p_hyb, stroke=1, fill=0)

    c.setFillColor(CRIMSON)
    c.setFont("TNR-B", 16.0)
    c.drawString(gx0 + 14, gy0 + gh - 24, "21700 3C Dry Air: 313.1 K")
    c.setFillColor(TEAL)
    c.drawString(gx0 + 14, gy0 + 8, "Hybrid PCM + Liquid: 303.9 K")

    c.setFillColor(INK)
    c.setFont("TNR-B", 17.0)
    c.drawString(x2 + 22, cy + 112, "Ghia RMSE: 0.0062  \u00b7  PISO: 0.068%")
    c.drawString(x2 + 22, cy + 80, "CLSVOF \u0394p: 2.00%  \u00b7  MHD: 0.35%")
    draw_tokens(
        c,
        x2 + 22,
        cy + 48,
        [("De\u2013Dalal Nu: 8.77  \u00b7  P", 0), ("1", -2.5), (" Rad: 3.27\u00d7", 0)],
        font="TNR-B",
        size=17.0,
        color=INK,
    )
    c.setFillColor(SLATE)
    c.setFont("TNR", 16.5)
    c.drawString(x2 + 22, cy + 12, "Taylor EHD core field within 3.10%")

    # --- CARD 3: 3D CAD, Adjoint & 100 Solvers ---
    x3 = xs[2]
    c.setFillColor(NAVY)
    c.setFont("TNR-B", 21.0)
    c.drawString(x3 + 22, cy + ch - 42, "3. 3D CAD & Adjoint")
    c.setStrokeColor(HAIR)
    c.line(x3 + 22, cy + ch - 58, x3 + cw - 22, cy + ch - 58)

    c.setFillColor(PANEL_BG)
    c.roundRect(x3 + 22, cy + 148, cw - 44, 138, 8, stroke=0, fill=1)
    draw_iso_wedge_hex_block(c, x3 + 160, cy + 172, sx=38.0, sy=15.5, sz=24.5)
    draw_tokens_centred(
        c,
        x3 + 160,
        cy + 154,
        [("Hex + Wedge  \u00b7  3D GCL = 7.5 \u00d7 10", 0), ("\u221218", 4.0)],
        font="TNR-B",
        size=14.2,
        color=COBALT,
    )

    c.setFillColor(TEAL)
    c.setFont("TNR-B", 27.5)
    c.drawString(x3 + 22, cy + 104, "\u221279.2% Fin Compliance")
    c.setFillColor(INK)
    c.setFont("TNR-B", 17.0)
    c.drawString(x3 + 22, cy + 72, "\u221267.5% AUV Drag  \u00b7  77\u00d7 FNO-2D")
    c.setFillColor(SLATE)
    c.setFont("TNR", 16.5)
    c.drawString(x3 + 22, cy + 38, "Kelly Red-Green AMR (2.32\u00d7, GCL = 0)")
    c.drawString(x3 + 22, cy + 12, "100 verified open-source CFD solvers")

    c.save()
    shutil.copy2(pdf_path, os.path.join(ROOT, "Graphical_Abstract.pdf"))
    return pdf_path


def render_png_qa(pdf_paths):
    for p in pdf_paths:
        with open(p, "rb") as fb:
            raw = fb.read()
        assert b"0 0 0 rg" not in raw and b"0 0 0 RG" not in raw, f"Pure black stream in {p}"
        doc = fitz.open(p)
        pix = doc[0].get_pixmap(dpi=240, alpha=False)
        png_path = p.replace(".pdf", ".png")
        pix.save(png_path)
        doc.close()
        if os.path.basename(p) == "Graphical_Abstract.pdf":
            shutil.copy2(png_path, os.path.join(ROOT, "Graphical_Abstract.png"))
        print(f"Generated {os.path.basename(p)} + 240-DPI PNG {os.path.basename(png_path)}")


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
        build_graphical_abstract(),
    ]
    render_png_qa(pdfs)


if __name__ == "__main__":
    main()
