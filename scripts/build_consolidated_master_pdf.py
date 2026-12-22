#!/usr/bin/env python3
"""
Combine the system overview diagram, single-column 14-pt review manuscript,
two-column IEEE Transactions manuscript, widescreen presentation slides,
and ISO A0 research poster by Arpan Nishu and Nanda Kishore (IIT Guwahati)
into a single bookmarked PDF (`AnuPravaha_X_All_Documents.pdf`) with plain
author names and zero cover-letter or declaration boilerplate.
"""

from __future__ import annotations
import io
import os
from typing import List, Tuple
import fitz
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

PAPER_HEX = "#F4F7FB"
WHITE_HEX = "#FFFFFF"
HAIR_HEX = "#CBD5E1"
NAVY_HEX = "#1B365D"
INK_HEX = "#183153"
MUTED_HEX = "#475569"
COBALT_HEX = "#1D5AA6"


def _register_fonts() -> Tuple[str, str]:
    reg_p = "/System/Library/Fonts/Supplemental/Times New Roman.ttf"
    bold_p = "/System/Library/Fonts/Supplemental/Times New Roman Bold.ttf"
    if os.path.exists(reg_p) and os.path.exists(bold_p):
        pdfmetrics.registerFont(TTFont("TNR", reg_p))
        pdfmetrics.registerFont(TTFont("TNR-Bold", bold_p))
        return "TNR", "TNR-Bold"
    return "Times-Roman", "Times-Bold"


def _make_divider_pdf(title: str, subtitle: str, page_count: int) -> bytes:
    f_reg, f_bold = _register_fonts()
    W, H = 612.0, 792.0
    buf = io.BytesIO()
    c = canvas.Canvas(buf, pagesize=(W, H))

    c.setFillColor(HexColor(WHITE_HEX))
    c.rect(0, 0, W, H, stroke=0, fill=1)

    c.setFillColor(HexColor(PAPER_HEX))
    c.setStrokeColor(HexColor(HAIR_HEX))
    c.setLineWidth(1.2)
    c.roundRect(54, 210, W - 108, 380, 12, stroke=1, fill=1)

    c.setFillColor(HexColor(NAVY_HEX))
    c.setFont(f_bold, 24.0)
    words = title.split()
    lines, cur = [], ""
    for w in words:
        test = (cur + " " + w).strip()
        if pdfmetrics.stringWidth(test, f_bold, 24.0) <= (W - 180):
            cur = test
        else:
            lines.append(cur)
            cur = w
    if cur:
        lines.append(cur)

    ty = 524
    for ln in lines[:3]:
        c.drawString(88, ty, ln)
        ty -= 34

    c.setStrokeColor(HexColor(COBALT_HEX))
    c.setLineWidth(1.8)
    c.line(88, ty + 8, 196, ty + 8)

    c.setFillColor(HexColor(INK_HEX))
    c.setFont(f_reg, 15.5)
    sub_words = subtitle.split()
    slines, scur = [], ""
    for w in sub_words:
        test = (scur + " " + w).strip()
        if pdfmetrics.stringWidth(test, f_reg, 15.5) <= (W - 180):
            scur = test
        else:
            slines.append(scur)
            scur = w
    if scur:
        slines.append(scur)

    sy = ty - 24
    for sln in slines[:4]:
        c.drawString(88, sy, sln)
        sy -= 23

    c.setFillColor(HexColor(MUTED_HEX))
    c.setFont(f_reg, 14.0)
    c.drawString(
        88,
        244,
        f"Arpan Nishu & Nanda Kishore  \u00b7  IIT Guwahati  ({page_count} page{'s' if page_count != 1 else ''})",
    )

    c.showPage()
    c.save()
    raw = buf.getvalue()
    assert b"0 0 0 rg" not in raw and b"0 0 0 RG" not in raw
    return raw


def _make_cover_and_toc_pdf(manifest: List[dict]) -> Tuple[bytes, List[Tuple[int, float, float, float, float]]]:
    f_reg, f_bold = _register_fonts()
    W, H = 612.0, 792.0
    buf = io.BytesIO()
    c = canvas.Canvas(buf, pagesize=(W, H))

    PAPER = HexColor(PAPER_HEX)
    WHITE = HexColor(WHITE_HEX)
    HAIR = HexColor(HAIR_HEX)
    NAVY = HexColor(NAVY_HEX)
    INK = HexColor(INK_HEX)
    MUTED = HexColor(MUTED_HEX)
    COBALT = HexColor(COBALT_HEX)

    # --- PAGE 1: PLAIN ACADEMIC TITLE PAGE ---
    c.setFillColor(WHITE)
    c.rect(0, 0, W, H, stroke=0, fill=1)

    logo_p = "/Users/arpannishu/TeXPad Projects/SoAS Master Report (Overleaf)/IIT_Guwahati_Logo.png"
    if os.path.exists(logo_p):
        c.drawImage(logo_p, 68, 636, width=72, height=72, mask="auto")

    c.setFillColor(NAVY)
    c.setFont(f_bold, 17.0)
    c.drawString(154, 678, "Indian Institute of Technology Guwahati")
    c.setFillColor(MUTED)
    c.setFont(f_reg, 14.0)
    c.drawString(154, 654, "Guwahati 781039, Assam, India")

    c.setStrokeColor(HAIR)
    c.setLineWidth(1.1)
    c.line(68, 612, W - 68, 612)

    c.setFillColor(NAVY)
    c.setFont(f_bold, 24.5)
    c.drawString(68, 550, "AnuPravaha-X: A Two- and Three-Dimensional")
    c.drawString(68, 516, "C++20 Parallel and Differentiable")
    c.drawString(68, 482, "Finite-Volume Multiphysics Solver on")
    c.drawString(68, 448, "Hybrid Unstructured Meshes")

    c.setStrokeColor(COBALT)
    c.setLineWidth(2.0)
    c.line(68, 418, 188, 418)

    c.setFillColor(NAVY)
    c.setFont(f_bold, 16.5)
    c.drawString(68, 366, "Arpan Nishu")
    c.setFillColor(INK)
    c.setFont(f_reg, 14.5)
    c.drawString(68, 344, "Department of Biosciences and Bioengineering, IIT Guwahati")
    c.setFillColor(MUTED)
    c.setFont(f_reg, 14.0)
    c.drawString(68, 323, "n.arpan@iitg.ac.in")

    c.setFillColor(NAVY)
    c.setFont(f_bold, 16.5)
    c.drawString(68, 276, "Nanda Kishore")
    c.setFillColor(INK)
    c.setFont(f_reg, 14.5)
    c.drawString(68, 254, "Department of Chemical Engineering, IIT Guwahati")
    c.setFillColor(MUTED)
    c.setFont(f_reg, 14.0)
    c.drawString(68, 233, "nkishore@iitg.ac.in")

    c.setStrokeColor(HAIR)
    c.line(68, 118, W - 68, 118)
    c.setFillColor(MUTED)
    c.setFont(f_reg, 14.0)
    c.drawString(68, 92, "December 2026")
    c.showPage()

    # --- PAGE 2: PLAIN CONTENTS PAGE ---
    c.setFillColor(WHITE)
    c.rect(0, 0, W, H, stroke=0, fill=1)

    c.setFillColor(NAVY)
    c.setFont(f_bold, 22.0)
    c.drawString(68, 694, "Contents")
    c.setStrokeColor(HAIR)
    c.setLineWidth(1.1)
    c.line(68, 674, W - 68, 674)

    link_boxes: List[Tuple[int, float, float, float, float]] = []
    ry = 620.0
    for idx, item in enumerate(manifest, start=1):
        c.setFillColor(PAPER)
        c.setStrokeColor(HAIR)
        c.roundRect(68, ry - 14, W - 136, 54, 8, stroke=1, fill=1)
        c.setFillColor(NAVY)
        c.setFont(f_bold, 15.5)
        c.drawString(84, ry + 13, f"{idx}.  {item['short_title']}")
        c.setFillColor(MUTED)
        c.setFont(f_reg, 14.0)
        c.drawString(108, ry - 6, item["note"])
        c.setFillColor(COBALT)
        c.setFont(f_bold, 15.0)
        c.drawRightString(W - 84, ry + 13, f"Page {item['start_page']}")

        y_top_fitz = H - (ry + 40.0)
        y_bot_fitz = H - (ry - 14.0)
        link_boxes.append((item["start_page"], 68.0, y_top_fitz, W - 68.0, y_bot_fitz))
        ry -= 76.0

    c.showPage()
    c.save()
    raw = buf.getvalue()
    assert b"0 0 0 rg" not in raw and b"0 0 0 RG" not in raw
    return raw, link_boxes


def main() -> None:
    sections = [
        (
            "System Overview Diagram",
            "Overview of Krylov core, multiphysics, and 3D CAD",
            "Native vector summary of preconditioned Krylov speedups, coupled multiphysics validation, and 3D wedge-hexahedron CAD with discrete-adjoint optimization.",
            os.path.join(ROOT, "Graphical_Abstract.pdf"),
        ),
        (
            "Single-Column Manuscript (14 pt)",
            "Double-spaced 14-pt manuscript (8 figures, 5 tables)",
            "Full single-column 14-pt technical manuscript with 8 vector figures, 5 tables, and primary literature references.",
            os.path.join(ROOT, "AnuPravaha_X_IEEEtran.pdf"),
        ),
        (
            "Two-Column IEEE Manuscript",
            "Two-column IEEE Transactions camera-ready layout",
            "Two-column IEEE Transactions camera-ready layout with full-page-width figures and tables.",
            os.path.join(ROOT, "AnuPravaha_X_IEEE_2Col_CameraReady.pdf"),
        ),
        (
            "Presentation Slides",
            "15 widescreen presentation slides",
            "15-slide widescreen presentation covering hybrid topology, MMS verification, coupled multiphysics, parallel linear algebra, and technical discussion.",
            os.path.join(ROOT, "AnuPravaha_X_Presentation.pdf"),
        ),
        (
            "ISO A0 Research Poster",
            "Landscape A0 vector research poster",
            "ISO A0 landscape research poster with native vector charts, 3D polyhedral and Red-Green AMR schematics, closed-form equations, and abbreviation table.",
            os.path.join(ROOT, "AnuPravaha_X_A0_Research_Poster.pdf"),
        ),
    ]

    cur_page = 3
    manifest = []
    dividers = []
    sub_docs = []

    for entry in sections:
        stitle, short_note, desc = entry[0], entry[1], entry[2]
        paths = entry[3:]
        p_cnt = 0
        opened = []
        for p in paths:
            assert os.path.exists(p), f"Missing PDF for consolidation: {p}"
            d = fitz.open(p)
            p_cnt += len(d)
            opened.append(d)
        div_bytes = _make_divider_pdf(stitle, desc, p_cnt)
        manifest.append({
            "short_title": stitle,
            "note": f"{short_note} ({p_cnt}p)",
            "start_page": cur_page,
            "content_page": cur_page + 1,
            "pages": p_cnt,
        })
        dividers.append(div_bytes)
        sub_docs.append(opened)
        cur_page += 1 + p_cnt

    cover_toc_bytes, link_boxes = _make_cover_and_toc_pdf(manifest)

    master = fitz.open("pdf", cover_toc_bytes)
    for div_b, doc_list in zip(dividers, sub_docs):
        div_doc = fitz.open("pdf", div_b)
        master.insert_pdf(div_doc)
        div_doc.close()
        for d in doc_list:
            master.insert_pdf(d)
            d.close()

    toc_page = master[1]
    for target_p1, x0, y0, x1, y1 in link_boxes:
        toc_page.insert_link({
            "kind": fitz.LINK_GOTO,
            "from": fitz.Rect(x0, y0, x1, y1),
            "page": target_p1 - 1,
        })

    pdf_toc = [
        [1, "Title Page \u2014 Arpan Nishu & Nanda Kishore", 1],
        [1, "Contents", 2],
    ]
    for idx, item in enumerate(manifest, start=1):
        pdf_toc.append([1, f"{idx}. {item['short_title']}", item["start_page"]])
    master.set_toc(pdf_toc)

    out_master = os.path.join(ROOT, "AnuPravaha_X_All_Documents.pdf")
    master.save(out_master, deflate=True)
    master.close()

    chk = fitz.open(out_master)
    n_tot = len(chk)
    n_bm = len(chk.get_toc())
    chk.close()
    print(f"[OK] Built Combined PDF: {os.path.basename(out_master)} ({n_tot} pages, {n_bm} bookmarks, {os.path.getsize(out_master)/1e6:.2f} MB)")


if __name__ == "__main__":
    main()
