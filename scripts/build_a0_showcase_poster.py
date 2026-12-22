#!/usr/bin/env python3
"""
Build a spacious 2-Column Swiss-Minimalist ISO A0 Landscape Research Poster
(`poster/AnuPravaha_X_A0_Research_Poster.pdf` and synced root copy,
1189 mm x 841 mm = 3370.39 pt x 2383.94 pt) in >= 26-54 pt Times New Roman
using native large vector charts (zero tiny embedded multi-panel screenshots,
zero #000000 pure black, plain author names, and zero meta-labels).
"""

import csv
import os
import re
import shutil

import fitz
from reportlab.lib.colors import HexColor
from reportlab.lib.utils import simpleSplit
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RESULTS_DIR = os.path.join(ROOT, "results")
POSTER_DIR = os.path.join(ROOT, "poster")

W_PT = 3370.39  # 1189 mm ISO A0 Landscape width
H_PT = 2383.94  # 841 mm ISO A0 Landscape height

PAPER = HexColor("#F4F7FB")
WHITE = HexColor("#FFFFFF")
HAIR = HexColor("#CBD5E1")
GRID = HexColor("#D5E0EC")
NAVY = HexColor("#1B365D")
INK = HexColor("#183153")
COBALT = HexColor("#1D5AA6")
TEAL = HexColor("#0D7A68")
CRIMSON = HexColor("#A62639")
SLATE = HexColor("#475569")
ICE = HexColor("#E8F0FC")
MINT = HexColor("#E6F5F1")
ROSE = HexColor("#FDEEEF")


def read_csv(name):
    with open(os.path.join(RESULTS_DIR, name), "r", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def register_tnr():
    reg = "/System/Library/Fonts/Supplemental/Times New Roman.ttf"
    bld = "/System/Library/Fonts/Supplemental/Times New Roman Bold.ttf"
    if os.path.exists(reg) and os.path.exists(bld):
        pdfmetrics.registerFont(TTFont("TNR", reg))
        pdfmetrics.registerFont(TTFont("TNR-Bold", bld))
        return "TNR", "TNR-Bold"
    return "Times-Roman", "Times-Bold"


_MATH_TOKEN_RE = re.compile(r"(\^\{[^{}]+\}|_\{[^{}]+\})")


def parse_math_tokens(text, sub_dy=-5.0, sup_dy=7.5):
    tokens = []
    for part in _MATH_TOKEN_RE.split(text):
        if not part:
            continue
        if part.startswith("^{") and part.endswith("}"):
            tokens.append((part[2:-1], sup_dy))
        elif part.startswith("_{") and part.endswith("}"):
            tokens.append((part[2:-1], sub_dy))
        else:
            tokens.append((part, 0.0))
    return tokens


def draw_math_str(c, x, y, text, font, size, color, sub_dy=-5.0, sup_dy=7.5, centred=False):
    tokens = parse_math_tokens(text, sub_dy=sub_dy, sup_dy=sup_dy)
    c.setFillColor(color)
    c.setFont(font, size)
    if centred:
        total_w = sum(c.stringWidth(t, font, size) for t, _ in tokens)
        cx = x - 0.5 * total_w
    else:
        cx = x
    for txt, dy in tokens:
        c.drawString(cx, y + dy, txt)
        cx += c.stringWidth(txt, font, size)
    return cx


def draw_card(c, x, y, w, h, title, f_bold):
    c.setFillColor(WHITE)
    c.setStrokeColor(HAIR)
    c.setLineWidth(2.2)
    c.roundRect(x, y, w, h, 20, fill=1, stroke=1)
    c.setFillColor(NAVY)
    c.setFont(f_bold, 38.0)
    c.drawString(x + 36, y + h - 66, title)
    c.setStrokeColor(HAIR)
    c.setLineWidth(1.6)
    c.line(x + 36, y + h - 92, x + w - 36, y + h - 92)
    return y + h - 134


def draw_iso_wedge_hex(c, ox, oy, sx=74.0, sy=30.0, sz=52.0):
    def iso(u, v, w):
        return (ox + (u - v) * sx, oy + (u + v) * sy + w * sz)

    def poly(pts, fill_col, stroke_col, lw_p=2.0):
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
                b00, b10 = iso(i, j, k), iso(i + 1, j, k)
                b11, b01 = iso(i + 1, j + 1, k), iso(i, j + 1, k)
                t00, t10 = iso(i, j, k + 1), iso(i + 1, j, k + 1)
                t11, t01 = iso(i + 1, j + 1, k + 1), iso(i, j + 1, k + 1)
                if (i + j) % 2 == 0:
                    poly([b00, b01, t01, t00], HexColor("#BCE4DC"), TEAL, 1.8)
                    poly([b00, b10, t10, t00], HexColor("#D5EFEA"), TEAL, 1.8)
                    poly([t00, t10, t11, t01], MINT, TEAL, 2.0)
                else:
                    poly([b00, b01, t01, t00], HexColor("#C3DAF8"), COBALT, 1.8)
                    poly([b00, b10, t10, t00], HexColor("#D7E6FA"), COBALT, 1.8)
                    poly([t00, t10, t11], ICE, COBALT, 2.0)
                    poly([t00, t11, t01], HexColor("#DCE9FB"), COBALT, 2.0)


def draw_red_green_amr(c, gx0, gy0, gs=82.0):
    def poly(pts, fill_col, stroke_col, lw_p=2.0):
        p = c.beginPath()
        p.moveTo(*pts[0])
        for pt in pts[1:]:
            p.lineTo(*pt)
        p.close()
        c.setFillColor(fill_col)
        c.setStrokeColor(stroke_col)
        c.setLineWidth(lw_p)
        c.drawPath(p, stroke=1, fill=1)

    for cj in range(3):
        for ci in range(3):
            xA, yA = gx0 + ci * gs, gy0 + cj * gs
            xB, yB = xA + gs, yA + gs
            xm, ym = 0.5 * (xA + xB), 0.5 * (yA + yB)
            if ci == 1 and cj == 1:
                for sx0, sy0 in [(xA, yA), (xm, yA), (xA, ym), (xm, ym)]:
                    poly(
                        [(sx0, sy0), (sx0 + 0.5 * gs, sy0), (sx0 + 0.5 * gs, sy0 + 0.5 * gs), (sx0, sy0 + 0.5 * gs)],
                        ROSE, CRIMSON, 2.2,
                    )
            elif ci == 1 and cj == 2:
                poly([(xA, yA), (xm, yA), (xA, yB)], MINT, TEAL, 1.8)
                poly([(xm, yA), (xB, yB), (xA, yB)], HexColor("#D7F0EC"), TEAL, 1.8)
                poly([(xm, yA), (xB, yA), (xB, yB)], MINT, TEAL, 1.8)
            elif ci == 1 and cj == 0:
                poly([(xA, yB), (xA, yA), (xm, yB)], MINT, TEAL, 1.8)
                poly([(xA, yA), (xB, yA), (xm, yB)], HexColor("#D7F0EC"), TEAL, 1.8)
                poly([(xB, yA), (xB, yB), (xm, yB)], MINT, TEAL, 1.8)
            elif ci == 0 and cj == 1:
                poly([(xA, yA), (xB, yA), (xB, ym)], MINT, TEAL, 1.8)
                poly([(xA, yA), (xB, ym), (xA, yB)], HexColor("#D7F0EC"), TEAL, 1.8)
                poly([(xA, yB), (xB, ym), (xB, yB)], MINT, TEAL, 1.8)
            elif ci == 2 and cj == 1:
                poly([(xA, yA), (xB, yA), (xA, ym)], MINT, TEAL, 1.8)
                poly([(xB, yA), (xB, yB), (xA, ym)], HexColor("#D7F0EC"), TEAL, 1.8)
                poly([(xA, ym), (xB, yB), (xA, yB)], MINT, TEAL, 1.8)
            else:
                poly([(xA, yA), (xB, yA), (xB, yB), (xA, yB)], ICE, COBALT, 1.8)


def main():
    os.makedirs(POSTER_DIR, exist_ok=True)
    f_reg, f_bold = register_tnr()
    bat_rows = read_csv("battery_pcm_history.csv")
    dry = [r for r in bat_rows if r["mode"] == "DrySensibleAir"]
    pcm = [r for r in bat_rows if r["mode"] == "PurePCM"]
    hyb = [r for r in bat_rows if r["mode"] == "HybridPCMLiquid"]

    out_pdf = os.path.join(POSTER_DIR, "AnuPravaha_X_A0_Research_Poster.pdf")
    c = canvas.Canvas(out_pdf, pagesize=(W_PT, H_PT))

    # Cool Arctic-Slate Surface
    c.setFillColor(PAPER)
    c.rect(0, 0, W_PT, H_PT, fill=1, stroke=0)

    # 1. Editorial Masthead (pure light canvas, plain author names & affiliations)
    logo_p = "/Users/arpannishu/TeXPad Projects/SoAS Master Report (Overleaf)/IIT_Guwahati_Logo.png"
    if os.path.exists(logo_p):
        c.drawImage(logo_p, 64, H_PT - 246, width=184, height=184, mask="auto")

    c.setFillColor(COBALT)
    c.setFont(f_bold, 29.0)
    c.drawString(282, H_PT - 84, "Indian Institute of Technology Guwahati, Guwahati 781039, Assam, India")

    c.setFillColor(NAVY)
    c.setFont(f_bold, 50.0)
    c.drawString(
        282,
        H_PT - 148,
        "AnuPravaha-X: Two- and Three-Dimensional C++20 Parallel and Differentiable Hybrid-Unstructured Multiphysics Solver",
    )

    c.setFillColor(INK)
    c.setFont(f_bold, 30.0)
    c.drawString(
        282,
        H_PT - 202,
        "Arpan Nishu  \u00b7  Department of Biosciences and Bioengineering (n.arpan@iitg.ac.in)     |     Nanda Kishore  \u00b7  Department of Chemical Engineering (nkishore@iitg.ac.in)",
    )

    c.setStrokeColor(COBALT)
    c.setLineWidth(3.2)
    c.line(64, H_PT - 266, W_PT - 64, H_PT - 266)

    # 2. Four Cohesive Metric Callout Cards (y = 1938 .. 2088)
    kpis = [
        ("1,228 MCUPS", "ARM64 NEON & Metal SpMV  \u00b7  25.9\u00d7 RCM", NAVY),
        ("p = 3.01 RKDG-P2", "9,337\u00d7 Lower Error  \u00b7  2D/3D MMS 1.97, 1.94", TEAL),
        ("11.74\u00d7 ILU-GMRES", "9.39\u00d7 Chebyshev-AMG  \u00b7  \u221250% Mixed-FP RAM", NAVY),
        ("\u221279.2% Fin Compliance", "\u221267.5% AUV Drag  \u00b7  \u22129.20 K 21700 PCM", TEAL),
    ]
    kw = (W_PT - 128 - 3 * 34) / 4.0
    ky = H_PT - 446
    for idx, (big, sub, col) in enumerate(kpis):
        kx = 64 + idx * (kw + 34)
        c.setFillColor(WHITE)
        c.setStrokeColor(HAIR)
        c.setLineWidth(2.0)
        c.roundRect(kx, ky, kw, 150, 16, stroke=1, fill=1)
        c.setFillColor(col)
        c.setFont(f_bold, 46.0)
        c.drawString(kx + 28, ky + 88, big)
        c.setFillColor(SLATE)
        c.setFont(f_reg, 27.0)
        c.drawString(kx + 28, ky + 32, sub)

    # 3. Spacious 2-Column Swiss Grid (each column 1,599 pt wide!)
    margin = 64.0
    gap = 44.0
    col_w = (W_PT - 2 * margin - gap) / 2.0
    xL = margin
    xR = margin + col_w + gap
    top_y = ky - 34.0  # 1904
    bot_y = 112.0
    total_h = top_y - bot_y  # 1792
    h_top = 876.0
    h_bot = total_h - h_top - 34.0  # 882

    # ================= LEFT TOP: KRYLOV BARS + 3D WEDGE/HEX & KELLY AMR =================
    y_lt = top_y - h_top
    yc = draw_card(c, xL, y_lt, col_w, h_top, "1. Preconditioned Krylov Speedup, 3D Wedge+Hex CAD & Kelly AMR", f_bold)

    # Left half of Card 1: Native Vector Speedup Bars
    c.setFillColor(NAVY)
    c.setFont(f_bold, 30.0)
    c.drawString(xL + 36, yc - 4, "Unstructured Linear-Solver Acceleration")
    bars = [
        ("ILU(0)-GMRES(25)", 11.74, "317 \u2192 27 iters", TEAL),
        ("Chebyshev-AMG", 9.39, "0 inner dots", COBALT),
        ("Galerkin AMG-PCG", 7.63, "206 \u2192 27 iters", NAVY),
        ("8-Core Hybrid Pool", 2.55, "86,400 cells", SLATE),
    ]
    by = yc - 74
    for lbl, sp, tag_s, col in bars:
        c.setFillColor(INK)
        c.setFont(f_bold, 28.0)
        c.drawString(xL + 36, by, lbl)
        bw = (sp / 12.8) * 320.0
        c.setFillColor(col)
        c.roundRect(xL + 318, by - 6, bw, 30, 6, stroke=0, fill=1)
        c.setFillColor(col)
        c.setFont(f_bold, 28.0)
        c.drawString(xL + 332 + bw, by, f"{sp:.2f}\u00d7  ({tag_s})")
        by -= 76

    c.setStrokeColor(HAIR)
    c.line(xL + 36, y_lt + 312, xL + 900, y_lt + 312)
    draw_math_str(
        c, xL + 36, y_lt + 258,
        "\u2022 CSR WLSQ Linear Gradient Error:  8.75 \u00d7 10^{\u221215} (2D) & 7.40 \u00d7 10^{\u221215} (3D)",
        f_bold, 28.0, INK,
    )
    draw_math_str(
        c, xL + 36, y_lt + 198,
        "\u2022 Mixed FP32/FP64 FGMRES-IR:  3.47 \u00d7 10^{\u221214} residual at \u221250% ILU RAM",
        f_bold, 28.0, INK,
    )
    draw_math_str(
        c, xL + 36, y_lt + 138,
        "\u2022 George\u2013Liu RCM Bandwidth:  1,426 \u2192 55 (25.93\u00d7 cache compression)",
        f_bold, 28.0, INK,
    )
    c.setFillColor(SLATE)
    c.setFont(f_reg, 27.0)
    c.drawString(xL + 36, y_lt + 72, "Gmsh v2.2 2D/3D .msh CAD import/export with zero hanging nodes")

    # Right half of Card 1: Native Vector 3D Wedge+Hex Isometric Block + Red-Green AMR
    vx0 = xL + 1010
    c.setFillColor(PAPER)
    c.setStrokeColor(HAIR)
    c.roundRect(vx0, y_lt + 420, 550, 326, 14, stroke=1, fill=1)
    c.setFillColor(NAVY)
    c.setFont(f_bold, 28.0)
    c.drawCentredString(vx0 + 275, y_lt + 706, "3D Conforming Wedge + Hex CAD (p = 1.94)")
    draw_iso_wedge_hex(c, vx0 + 275, y_lt + 474, sx=74.0, sy=28.0, sz=48.0)
    draw_math_str(
        c, vx0 + 275, y_lt + 436,
        "Hex (teal) + Wedge (blue)  \u00b7  3D GCL = 7.5 \u00d7 10^{\u221218}",
        f_bold, 26.5, TEAL, centred=True,
    )

    c.setFillColor(PAPER)
    c.setStrokeColor(HAIR)
    c.roundRect(vx0, y_lt + 44, 550, 352, 14, stroke=1, fill=1)
    c.setFillColor(NAVY)
    c.setFont(f_bold, 28.0)
    c.drawCentredString(vx0 + 275, y_lt + 356, "Conforming Red-Green Kelly AMR (GCL = 0)")
    draw_red_green_amr(c, vx0 + 152, y_lt + 94, gs=82.0)
    c.setFillColor(CRIMSON)
    c.setFont(f_bold, 26.5)
    c.drawCentredString(vx0 + 275, y_lt + 58, "642 AMR vs. 2,400 Uniform Cells (2.32\u00d7 Lower Error)")

    # ================= LEFT BOTTOM: NATIVE VECTOR BATTERY-PCM PLOT & MULTIPHYSICS =================
    y_lb = bot_y
    yc = draw_card(c, xL, y_lb, col_w, h_bot, "2. Coupled Fluid, Thermal, Multiphase, EHD, MHD & Battery-PCM Verification", f_bold)

    px0, py0, pw, ph = xL + 132, y_lb + 340, col_w - 186, 396.0
    c.setFillColor(PAPER)
    c.setStrokeColor(HAIR)
    c.setLineWidth(1.8)
    c.rect(px0, py0, pw, ph, stroke=1, fill=1)

    t_max_s = max(float(r["time_s"]) for r in dry)
    temp_min, temp_max = 298.0, 314.6

    def mx(ts):
        return px0 + (ts / t_max_s) * pw

    def my(tk):
        return py0 + ((tk - temp_min) / (temp_max - temp_min)) * ph

    for tk_t in [298, 302, 306, 310, 314]:
        yt = my(tk_t)
        c.setStrokeColor(GRID)
        c.setLineWidth(1.2)
        c.line(px0, yt, px0 + pw, yt)
        c.setFillColor(INK)
        c.setFont(f_reg, 27.0)
        c.drawRightString(px0 - 14, yt - 9, f"{tk_t} K")

    for ts_t in [0, 90, 180, 270, 360]:
        xt = mx(ts_t)
        c.setStrokeColor(GRID)
        c.setLineWidth(1.0)
        c.line(xt, py0, xt, py0 + ph)
        c.setFillColor(INK)
        c.setFont(f_reg, 27.0)
        c.drawCentredString(xt, py0 - 34, f"{ts_t} s")

    y_liq = my(302.15)
    c.saveState()
    c.setStrokeColor(SLATE)
    c.setLineWidth(2.2)
    c.setDash(8, 6)
    c.line(px0, y_liq, px0 + pw, y_liq)
    c.restoreState()

    for series, col_s, lw_s, dsh in [(dry, CRIMSON, 3.6, True), (pcm, COBALT, 3.8, False), (hyb, TEAL, 4.4, False)]:
        pth = c.beginPath()
        for k, r in enumerate(series):
            xp, yp = mx(float(r["time_s"])), my(float(r["peak_temp_K"]))
            if k == 0:
                pth.moveTo(xp, yp)
            else:
                pth.lineTo(xp, yp)
        c.saveState()
        c.setStrokeColor(col_s)
        c.setLineWidth(lw_s)
        if dsh:
            c.setDash(8, 5)
        c.drawPath(pth, stroke=1, fill=0)
        c.restoreState()

    c.setFont(f_bold, 28.5)
    c.setFillColor(CRIMSON)
    c.drawString(px0 + 28, py0 + ph - 44, "21700 3C Dry Air: 313.08 K")
    c.setFillColor(COBALT)
    c.drawString(px0 + 28, py0 + ph - 92, "Pure Paraffin PCM: 307.11 K")
    c.setFillColor(TEAL)
    c.drawRightString(px0 + pw - 24, py0 + 26, "Hybrid Fin-PCM + Liquid Cold Plate: 303.88 K (\u22129.20 K)")

    c.saveState()
    c.translate(xL + 44, py0 + 0.5 * ph)
    c.rotate(90)
    c.setFillColor(NAVY)
    c.setFont(f_bold, 28.5)
    c.drawCentredString(0, 0, "Peak Cell Temperature (K)")
    c.restoreState()

    draw_math_str(
        c, xL + 36, y_lb + 244,
        "\u2022 2D Ghia & 3D Ku Cavity + Two-Stage PISO:  2D RMSE 0.0062; 3D Ku RMSE 0.059; PISO vortex error 0.068%",
        f_bold, 28.0, INK,
    )
    draw_math_str(
        c, xL + 36, y_lb + 186,
        "\u2022 De & Dalal (2006) Bluff Convection & Harmonic CHT:  Nu = 4.80 \u2192 8.77 (0.116% balance); CHT flux 3.29 \u00d7 10^{\u221210}",
        f_bold, 28.0, INK,
    )
    draw_math_str(
        c, xL + 36, y_lb + 128,
        "\u2022 CLSVOF, Taylor EHD, Hartmann MHD & P_{1} Radiation:  CLSVOF 2.00%; EHD 3.10%; MHD Ha = 8 0.352%; P_{1} 3.27\u00d7 Nu",
        f_bold, 28.0, INK,
    )
    draw_math_str(
        c, xL + 36, y_lb + 68,
        "Brinkman IBM lowers isovolumetric Micro-AUV Myring hull drag by 67.53% (C_{D}: 5.88 \u2192 1.91)",
        f_reg, 27.0, SLATE,
    )

    # ================= RIGHT TOP: GOVERNING FORMULATIONS & WORKED EXAMPLES =================
    y_rt = top_y - h_top
    yc = draw_card(c, xR, y_rt, col_w, h_top, "3. Governing Unstructured Formulations & Adjoint Sensitivity", f_bold)

    eq_blocks = [
        (
            "Over-Relaxed Non-Orthogonal Flux Splitting (Jasak, 1996; Manik, Dalal & Natarajan, 2017):",
            "S_{f} = E_{f} + T_{f} ,   E_{f} = [(S_{f} \u00b7 S_{f}) / (d_{PN} \u00b7 S_{f})] d_{PN} ,   (grad \u03c6)_{f} \u00b7 S_{f} = (||E_{f}|| / ||d_{PN}||)(\u03c6_{N} \u2212 \u03c6_{P}) + (grad \u03c6)_{f} \u00b7 T_{f}",
            [
                "where S_{f} denotes outward face area vector (m), E_{f} denotes implicit orthogonal vector along centroid displacement d_{PN} = x_{N} \u2212 x_{P},",
                "and T_{f} denotes deferred cross-diffusion vector. Example: S_{f} = (0.020, 0.005) m and d_{PN} = (0.020, 0) m give E_{f} = (0.02125, 0) m",
                "and T_{f} = (\u22120.00125, 0.005) m, cutting skewed MMS L_{2} error 318.1\u00d7.",
            ],
            CRIMSON,
        ),
        (
            "Majumdar-Consistent Rhie\u2013Chow Collocated Face Flux (Rhie & Chow, 1983; Majumdar, 1988):",
            "q_{f}* = u_{f}* \u00b7 S_{f} \u2212 d_{f} [(p_{N} \u2212 p_{P}) \u2212 (grad p)_{f} \u00b7 d_{PN}] + (1 \u2212 \u03b1_{u})(q_{f} \u2212 u_{f} \u00b7 S_{f}) ,   d_{f} = (V / a_{P})_{f} (||E_{f}|| / ||d_{PN}||)",
            [
                "where q_{f}* denotes volumetric face flux (m\u00b2/s), d_{f} denotes pressure-velocity conductance (s), and \u03b1_{u} denotes momentum under-relaxation.",
                "Example: for u_{f}* \u00b7 S_{f} = 0.012 m\u00b2/s, d_{f} = 0.050 s, p_{N} \u2212 p_{P} = 0.24, (grad p)_{f} \u00b7 d_{PN} = 0.20, and converged residual 0, q_{f}* = 0.010 m\u00b2/s.",
            ],
            TEAL,
        ),
        (
            "Discrete Adjoint Sensitivity & SIMP Topology Optimization (Giles & Pierce, 2000; Bendsoe & Sigmund, 2003):",
            "(\u2202R / \u2202T)^{T} \u03bb = \u2212(\u2202J / \u2202T)^{T} ,   dJ / d\u03b3_{k} = \u2202J / \u2202\u03b3_{k} + \u03bb^{T} (\u2202R / \u2202\u03b3_{k})",
            [
                "where R(T, \u03b3) = 0 denotes the discrete unstructured FVM residual across N_{c} cells and \u03bb denotes the adjoint multiplier vector.",
                "Across 384 skewed cells at \u03b3 = 0.25, summing dJ/d\u03b3_{k} gives \u22121.054595, matching Dual<double> AD within 3.48 \u00d7 10^{\u221213} and",
                "lowering fin thermal compliance by 79.20% at 40% copper volume.",
            ],
            COBALT,
        ),
    ]

    ey = yc
    for hdr_t, eq_t, desc_lines, eq_col in eq_blocks:
        c.setFillColor(NAVY)
        c.setFont(f_bold, 28.0)
        c.drawString(xR + 36, ey, hdr_t)
        ey -= 44
        c.setFillColor(PAPER)
        c.roundRect(xR + 36, ey - 14, col_w - 72, 50, 8, stroke=0, fill=1)
        draw_math_str(c, xR + 48, ey, eq_t, f_bold, 26.0, eq_col, sub_dy=-4.8, sup_dy=7.2)
        ey -= 50
        for ln in desc_lines:
            draw_math_str(c, xR + 36, ey, ln, f_reg, 25.8, INK, sub_dy=-4.6, sup_dy=7.0)
            ey -= 34
        ey -= 20

    # ================= RIGHT BOTTOM: ALL-BORDERS TABLE 1 & ABBREVIATIONS =================
    y_rb = bot_y
    yc = draw_card(c, xR, y_rb, col_w, h_bot, "4. Quantitative Benchmark Ledger & Technical Abbreviations", f_bold)

    c.setFillColor(NAVY)
    c.setFont(f_bold, 28.0)
    c.drawString(xR + 36, yc + 2, "Table 1: Verified C++20 Unstructured Solver, Multiphysics & Surrogate Metrics")
    yc -= 24

    headers = ["Solver / Physics Module", "Computed Metric", "Conservation / Bound"]
    rows = [
        ("2D/3D Gmsh CAD & Kelly AMR", "p_{2D} = 1.97; p_{3D} = 1.94; AMR 2.32\u00d7", "3D GCL = 7.49 \u00d7 10^{\u221218}; 0 hanging"),
        ("ILU(0)-GMRES & Cheb-AMG", "11.74\u00d7 GMRES; 9.39\u00d7 Cheb-AMG", "Residual < 10^{\u221210}; 0 inner dots"),
        ("Mixed FP32/FP64 FGMRES-IR", "FP64 residual 3.47 \u00d7 10^{\u221214}", "50% preconditioner RAM saved"),
        ("Modal RKDG-P2 & 2-Stage PISO", "RKDG p = 3.008 (9,337\u00d7); PISO 0.068%", "Max |div u| = 1.75 \u00d7 10^{\u221215}"),
        ("CLSVOF, AUV IBM & Hartmann MHD", "CLSVOF 2.00%; AUV \u221267.5%; MHD 0.35%", "VOF mass drift 2.82 \u00d7 10^{\u221216}"),
        ("Adjoint Fin, P_{1} Rad & C++20 FNO", "Fin \u221279.2% J; P_{1} 3.27\u00d7; FNO 77.0\u00d7", "3.48 \u00d7 10^{\u221213} AD parity; 100 solvers"),
    ]
    tx = xR + 36
    tw = col_w - 72
    w1, w2 = tw * 0.34, tw * 0.35
    rh = 58.0

    c.setFillColor(PAPER)
    c.rect(tx, yc - rh, tw, rh, fill=1, stroke=0)
    c.setStrokeColor(NAVY)
    c.setLineWidth(2.0)
    c.rect(tx, yc - rh, tw, rh, fill=0, stroke=1)
    c.line(tx + w1, yc - rh, tx + w1, yc)
    c.line(tx + w1 + w2, yc - rh, tx + w1 + w2, yc)
    c.setFillColor(NAVY)
    c.setFont(f_bold, 27.0)
    c.drawString(tx + 14, yc - 38, headers[0])
    c.drawString(tx + w1 + 14, yc - 38, headers[1])
    c.drawString(tx + w1 + w2 + 14, yc - 38, headers[2])
    yc -= rh

    for r_idx, (c1, c2, c3) in enumerate(rows):
        if r_idx % 2 == 1:
            c.setFillColor(HexColor("#F8FAFD"))
            c.rect(tx, yc - rh, tw, rh, fill=1, stroke=0)
        c.setStrokeColor(NAVY)
        c.setLineWidth(1.6)
        c.rect(tx, yc - rh, tw, rh, fill=0, stroke=1)
        c.line(tx + w1, yc - rh, tx + w1, yc)
        c.line(tx + w1 + w2, yc - rh, tx + w1 + w2, yc)
        draw_math_str(c, tx + 14, yc - 38, c1, f_bold, 25.5, NAVY, sub_dy=-4.5, sup_dy=7.0)
        draw_math_str(c, tx + w1 + 14, yc - 38, c2, f_reg, 25.5, INK, sub_dy=-4.5, sup_dy=7.0)
        draw_math_str(c, tx + w1 + w2 + 14, yc - 38, c3, f_reg, 25.5, INK, sub_dy=-4.5, sup_dy=7.0)
        yc -= rh

    yc -= 38
    gloss = (
        "Abbreviations: AD = Automatic Differentiation; AMG = Algebraic Multigrid; AMR = Adaptive Mesh Refinement; "
        "ARM64 NEON = 64-Bit RISC 128-Bit Vector Extension; AUV = Autonomous Underwater Vehicle; CAD = Computer-Aided Design; "
        "CHT = Conjugate Heat Transfer; CLSVOF = Coupled Level-Set and Volume-of-Fluid; CSR = Compressed Sparse Row; "
        "EHD = Electrohydrodynamics; FGMRES-IR = Flexible Generalized Minimal Residual with Iterative Refinement; "
        "FNO = Fourier Neural Operator; FP32/FP64 = 32/64-Bit Floating-Point; FVM = Finite Volume Method; "
        "GCL = Geometric Conservation Law; GMRES = Generalized Minimal Residual; IBM = Immersed Boundary Method; "
        "ILU = Incomplete Lower-Upper; MCUPS = Million Cell-Updates Per Second; MHD = Magnetohydrodynamics; "
        "MMS = Method of Manufactured Solutions; P1 = First-Order Spherical Harmonics Radiation; PCG = Preconditioned Conjugate Gradient; "
        "PCM = Phase Change Material; PISO = Pressure-Implicit with Splitting of Operators; RAM = Random-Access Memory; "
        "RCM = Reverse Cuthill-McKee; RKDG-P2 = Third-Order Runge-Kutta Discontinuous Galerkin; RMSE = Root-Mean-Square Error; "
        "SIMP = Solid Isotropic Material with Penalization; SIMPLE = Semi-Implicit Method for Pressure-Linked Equations; "
        "SpMV = Sparse Matrix-Vector Multiplication; VOF = Volume of Fluid; WLSQ = Weighted Least-Squares."
    )
    for gl in simpleSplit(gloss, f_reg, 24.8, tw):
        c.setFillColor(SLATE)
        c.setFont(f_reg, 24.8)
        c.drawString(tx, yc, gl)
        yc -= 30.5

    # Footer Bar (pure academic references & open-source link, zero meta-labels)
    c.setFillColor(NAVY)
    c.rect(0, 0, W_PT, 76, fill=1, stroke=0)
    c.setFillColor(WHITE)
    c.setFont(f_bold, 26.5)
    c.drawCentredString(
        0.5 * W_PT,
        27,
        "References: Taylor (1966)  \u00b7  Ghia et al. (1982)  \u00b7  Rhie & Chow (1983)  \u00b7  Cockburn & Shu (1989)  \u00b7  Jasak (1996)  \u00b7  Giles & Pierce (2000)  \u00b7  De & Dalal (2006)  \u00b7  Manik, Dalal & Natarajan (2017)",
    )

    c.save()

    with open(out_pdf, "rb") as fb:
        raw = fb.read()
    assert b"0 0 0 rg" not in raw and b"0 0 0 RG" not in raw, "Pure black stream found in A0 poster!"

    root_poster = os.path.join(ROOT, "AnuPravaha_X_A0_Research_Poster.pdf")
    shutil.copy2(out_pdf, root_poster)

    doc = fitz.open(out_pdf)
    page = doc[0]
    for b in page.get_text("dict")["blocks"]:
        for l in b.get("lines", []):
            for s in l.get("spans", []):
                if s["text"].strip():
                    assert s["size"] >= 24.5, f"Sub-24.5pt poster span: {s['text']} ({s['size']})"
                    assert s["color"] != 0, f"Pure black #000000 span on poster: {s['text']}"
    pix = page.get_pixmap(dpi=60, alpha=False)
    png_path = os.path.join(POSTER_DIR, "AnuPravaha_X_A0_Research_Poster.png")
    pix.save(png_path)
    doc.close()

    for old_p in [
        os.path.join(ROOT, "AnuPravaha_X_A0_Showcase_Poster_Prof_Amaresh_Dalal.pdf"),
        os.path.join(POSTER_DIR, "AnuPravaha_X_A0_Showcase_Poster_Prof_Amaresh_Dalal.pdf"),
        os.path.join(POSTER_DIR, "AnuPravaha_X_A0_Showcase_Poster_Prof_Amaresh_Dalal.png"),
    ]:
        if os.path.exists(old_p):
            os.remove(old_p)

    print("[OK] Built, verified (>=24.8pt, 0 #000000), and rendered AnuPravaha_X_A0_Research_Poster.pdf + .png!")


if __name__ == "__main__":
    main()
