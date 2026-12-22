import csv
import hashlib
import os
import re
import sys
import zipfile
import fitz  # PyMuPDF
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RESULTS_DIR = os.path.join(ROOT, "results")
FIGURES_DIR = os.path.join(ROOT, "figures")
REPORT_1COL_PDF = os.path.join(ROOT, "report", "AnuPravaha_X_IEEEtran.pdf")
REPORT_2COL_PDF = os.path.join(ROOT, "report", "AnuPravaha_X_IEEE_2Col_CameraReady.pdf")

BANNED_META_PHRASES = (
    "dossier",
    "cover letter",
    "editor-in-chief",
    "corresponding author",
    "first author",
    "second author",
    "1st author",
    "2nd author",
    "presented by",
    "supervisor",
    "author contributions",
    "42-gate",
    "zero pure-black",
    "grade a+",
    "viva defense",
    "0 unexplained",
)


def read_csv_rows(filename):
    path = os.path.join(RESULTS_DIR, filename)
    assert os.path.exists(path), f"Missing CSV output: {path}"
    with open(path, "r", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def test_mms_convergence_csv_and_second_order_accuracy():
    rows = read_csv_rows("mms_convergence.csv")
    corr = [r for r in rows if r["scheme"] == "NonOrtho_Corrected"]
    uncorr = [r for r in rows if r["scheme"] == "Uncorrected_Naive"]
    assert len(corr) >= 4 and len(uncorr) >= 4
    fine_order = float(corr[-1]["order_l2"])
    assert 1.90 <= fine_order <= 2.20, f"Expected ~2nd-order MMS accuracy, got {fine_order}"
    assert float(corr[-1]["l2_error"]) < 0.05 * float(uncorr[-1]["l2_error"])


def test_ghia_cavity_and_de_dalal_natural_convection_csvs():
    u_rows = read_csv_rows("cavity_ghia_u_profile.csv")
    v_rows = read_csv_rows("cavity_ghia_v_profile.csv")
    assert len(u_rows) == 17 and len(v_rows) == 17

    nc_rows = read_csv_rows("de_dalal_natural_convection.csv")
    assert len(nc_rows) == 3
    nus = [float(r["nu_hot"]) for r in nc_rows]
    assert nus[0] < nus[1] < nus[2], f"Nusselt numbers must increase monotonically: {nus}"
    for r in nc_rows:
        assert float(r["energy_balance_rel_err"]) < 0.02


def test_ehd_taylor_and_battery_pcm_csvs():
    ehd_rows = read_csv_rows("ehd_taylor_summary.csv")
    assert len(ehd_rows) == 2
    pro = next(r for r in ehd_rows if float(r["R_cond"]) > float(r["S_perm"]))
    obl = next(r for r in ehd_rows if float(r["R_cond"]) < float(r["S_perm"]))
    assert float(pro["pole_radial_vel"]) > 0.0
    assert float(obl["pole_radial_vel"]) < 0.0
    assert float(pro["core_field_rel_err"]) < 0.06
    assert float(obl["core_field_rel_err"]) < 0.06

    bat_rows = read_csv_rows("battery_pcm_history.csv")
    assert len(bat_rows) > 30
    final_t = max(float(r["time_s"]) for r in bat_rows)
    end_rows = {r["mode"]: r for r in bat_rows if abs(float(r["time_s"]) - final_t) < 1e-6}
    t_dry = float(end_rows["DrySensibleAir"]["peak_temp_K"])
    t_pcm = float(end_rows["PurePCM"]["peak_temp_K"])
    t_hyb = float(end_rows["HybridPCMLiquid"]["peak_temp_K"])
    assert t_dry > t_pcm + 3.0
    assert t_pcm > t_hyb + 0.8


def test_parallel_scaling_and_vtk_unstructured_outputs():
    sc_rows = read_csv_rows("parallel_scaling.csv")
    assert len(sc_rows) >= 4
    speedups = {int(r["threads"]): float(r["speedup"]) for r in sc_rows}
    assert abs(speedups[1] - 1.0) < 1e-6
    assert max(speedups.values()) > 1.80, f"Expected multi-core speedup > 1.8x, got {speedups}"

    for vtk_name in [
        "mms_skewed_hybrid.vtk",
        "cavity_re100_hybrid.vtk",
        "de_dalal_ra1e5_hybrid.vtk",
        "ehd_prolate_hybrid.vtk",
        "battery_hybrid_pcm.vtk",
        "hybrid_3d_mms_field.vtk",
        "cavity_3d_re100_wedge_hex.vtk",
        "piso_taylor_green_unsteady.vtk",
        "cht_solid_fluid_coupled.vtk",
        "clsvof_young_laplace_droplet.vtk",
        "ibm_micro_auv_myring_hull.vtk",
        "adjoint_topology_optimized_fin.vtk",
        "amr_kelly_refined_hybrid.vtk",
        "p1_radiation_participating_media.vtk",
    ]:
        p = os.path.join(RESULTS_DIR, vtk_name)
        assert os.path.exists(p), f"Missing VTK output {vtk_name}"
        with open(p, "r", encoding="utf-8") as f:
            head = f.read(512)
        assert "DATASET UNSTRUCTURED_GRID" in head

    for msh_name in ["sample_hybrid_cad.msh", "sample_hybrid_3d_cad.msh"]:
        msh_p = os.path.join(RESULTS_DIR, msh_name)
        assert os.path.isfile(msh_p), f"Missing Gmsh .msh CAD export: {msh_name}"
        with open(msh_p, "r", encoding="utf-8") as f:
            msh_head = f.read(256)
        assert "$MeshFormat" in msh_head and "$Nodes" in msh_head


def test_publication_figures_and_graphical_abstract_typography():
    expected_figs = [
        "fig1_mms_hybrid_convergence.pdf",
        "fig2_ghia_and_de_dalal_benchmarks.pdf",
        "fig3_ehd_and_battery_pcm_multiphysics.pdf",
        "fig4_parallel_scaling_and_architecture.pdf",
        "fig5_v6_gmres_piso_cht_3d_benchmarks.pdf",
        "fig6_v7_clsvof_auv_ibm_adjoint_topopt.pdf",
        "fig7_v8_mhd_hartmann_and_dg_p2_amr.pdf",
        "fig8_exascale_architecture_3d_cad_amr_pipeline.pdf",
        "Graphical_Abstract.pdf",
    ]
    for fname in expected_figs:
        fpath = os.path.join(FIGURES_DIR, fname)
        assert os.path.exists(fpath), f"Missing figure PDF: {fpath}"
        raw = open(fpath, "rb").read()
        assert b"0 0 0 rg" not in raw and b"0 0 0 RG" not in raw, f"Pure black stream in {fname}"
        doc = fitz.open(fpath)
        assert len(doc) == 1
        page = doc[0]
        if fname != "Graphical_Abstract.pdf":
            assert abs(page.rect.width - 468.0) < 0.5, f"Width must be 468.0 pt, got {page.rect.width}"
        else:
            assert abs(page.rect.width - 1080.0) < 0.5 and abs(page.rect.height - 500.0) < 0.5
        d = page.get_text("dict")
        spans = [
            s
            for b in d.get("blocks", [])
            for l in b.get("lines", [])
            for s in l.get("spans", [])
            if s.get("text", "").strip()
        ]
        assert len(spans) >= 8
        for s in spans:
            pt = s["size"] * 72.27 / 72.0
            assert pt >= 13.85, f"Sub-14pt figure text '{s['text']}' at {pt:.2f} pt in {fname}"
            assert s["color"] != 0, f"Pure black #000000 text '{s['text']}' found in {fname}"
            assert "_" not in s["text"] and "^" not in s["text"], f"Raw ASCII code syntax in {fname}: {s['text']}"
        doc.close()


def test_compiled_1col_and_2col_manuscripts_and_prose_hygiene():
    assert os.path.exists(REPORT_1COL_PDF), f"Missing 1-col manuscript PDF: {REPORT_1COL_PDF}"
    assert os.path.exists(REPORT_2COL_PDF), f"Missing 2-col IEEE PDF: {REPORT_2COL_PDF}"

    doc = fitz.open(REPORT_1COL_PDF)
    assert len(doc) >= 10, f"Expected multi-page 14pt manuscript, got {len(doc)} pages"
    p1_text = doc[0].get_text("text")
    p2_text = doc[1].get_text("text")
    full_1col_txt = "\n".join(pg.get_text("text") for pg in doc)
    assert "AnuPravaha" in p1_text and "Arpan Nishu" in p1_text and "Nanda Kishore" in p1_text
    assert "Abstract" not in p1_text, "Page 1 must be dedicated title/author cover page"
    assert "Abstract" in p2_text and "Index Terms" in p2_text and "interpolation." in p2_text, (
        "Complete Abstract & Index Terms must fit together on Page 2"
    )
    assert "?" not in full_1col_txt, "Undefined citation or reference [?] found in 1-col manuscript"
    norm_1col = re.sub(r"\s+", " ", full_1col_txt)
    assert "WLSQ" in norm_1col and "100-Package Solver Suite" in norm_1col, (
        "Table I and Table V must render completely without bottom clipping"
    )
    for bad in BANNED_META_PHRASES:
        assert bad not in full_1col_txt.lower(), f"Banned meta/role phrase '{bad}' in 1-col manuscript"

    for pno, page in enumerate(doc, start=1):
        d = page.get_text("dict")
        for b in d.get("blocks", []):
            for l in b.get("lines", []):
                for s in l.get("spans", []):
                    txt = s.get("text", "").strip()
                    if not txt:
                        continue
                    pt = s["size"] * 72.27 / 72.0
                    assert pt >= 13.85, f"Sub-14pt span '{txt}' ({pt:.2f} pt) on page {pno}"
                    assert s["color"] != 0, f"Pure black #000000 span '{txt}' on page {pno}"
    doc.close()

    doc2 = fitz.open(REPORT_2COL_PDF)
    assert len(doc2) >= 5
    full_2col_txt = "\n".join(pg.get_text("text") for pg in doc2)
    last_2col_txt = doc2[-1].get_text("text")
    assert "Arpan Nishu" in full_2col_txt and "Nanda Kishore" in full_2col_txt
    assert "?" not in full_2col_txt, "Undefined citation or reference [?] found in 2-col IEEE manuscript"
    assert "[31]" in last_2col_txt, "References must conclude the final page of 2-col IEEE manuscript (zero float dump)"
    for bad in BANNED_META_PHRASES:
        assert bad not in full_2col_txt.lower(), f"Banned phrase '{bad}' in 2-col IEEE manuscript"
    doc2.close()

    for src_p, root_name in [
        (REPORT_1COL_PDF, "AnuPravaha_X_IEEEtran.pdf"),
        (REPORT_2COL_PDF, "AnuPravaha_X_IEEE_2Col_CameraReady.pdf"),
    ]:
        root_p = os.path.join(ROOT, root_name)
        assert os.path.exists(root_p)
        with open(src_p, "rb") as f1, open(root_p, "rb") as f2:
            assert hashlib.md5(f1.read()).hexdigest() == hashlib.md5(f2.read()).hexdigest()

    # Enforce <= 34 words per prose sentence in LaTeX source
    tex_src = open(os.path.join(ROOT, "report", "AnuPravaha_X_IEEEtran.tex"), encoding="utf-8").read()
    clean = re.sub(r"\\begin\{(table|longtable|equation|tabularx|IEEEkeywords)\}.*?\\end\{\1\}", " ", tex_src, flags=re.S)
    clean = re.sub(r"\\begin\{figure\}\[!htbp\].*?\\figexplain\{", "Figure explanation: ", clean, flags=re.S)
    clean = re.sub(
        r"\\(title|iitgauthors|maketitle|bibliographystyle|bibliography|documentclass|input|label|centering|FloatBarrier|end\{figure\}|begin\{document\}|end\{document\}|section|subsection)\b(\{[^}]*\})?",
        " ",
        clean,
    )
    clean = re.sub(r"\\cite\{[^}]*\}", "", clean)
    clean = re.sub(r"\$[^$]*\$", "MATH", clean)
    clean = re.sub(r"\\[a-zA-Z]+\{([^}]*)\}", r"\1", clean)
    clean = re.sub(r"[{}~\\]", " ", clean)
    clean = re.sub(r"\s+", " ", clean)
    for sent in re.split(r"(?<=[.!?])\s+", clean):
        words = [w for w in sent.split() if any(ch.isalpha() for ch in w)]
        assert len(words) <= 34, f"Sentence exceeds 34 words ({len(words)}w): {sent[:120]}"


def test_100_repo_ecosystem_c_api_docx_slides_poster_combined_pdf_and_checksums():
    comp_dir = os.path.join(ROOT, "companion_solvers")
    assert os.path.isdir(comp_dir)
    comp_repos = sorted([d for d in os.listdir(comp_dir) if d.startswith("anupravaha-")])
    assert len(comp_repos) == 99, f"Expected 99 companion solvers (+1 root = 100), got {len(comp_repos)}"
    for slug in comp_repos:
        csv_p = os.path.join(comp_dir, slug, "results", "benchmark_metrics.csv")
        assert os.path.isfile(csv_p), f"Missing benchmark CSV in companion_solvers/{slug}"

    # Verify zero-copy Python ctypes C-ABI bindings to compiled libanupravaha
    py_pkg = os.path.join(ROOT, "python")
    if py_pkg not in sys.path:
        sys.path.insert(0, py_pkg)
    import anupravaha_py as ap
    st2d = ap.analyze_hybrid_2d(20, 20, 0.12, 4)
    assert st2d["max_gcl_residual"] < 1e-13 and st2d["linear_wlsq_error"] < 1e-13
    assert st2d["compression_ratio"] > 10.0
    adj = ap.compute_discrete_adjoint_numpy(12, 12, 0.10, 0.25)
    assert abs(float(adj["cell_sensitivities"].sum()) - adj["dJ_dgamma_global"]) < 1e-12
    v6 = ap.run_v6_frontier_benchmarks(False, 4)
    assert v6["gmres_speedup"] > 5.0 and v6["piso_ke_rel_error"] < 0.01 and v6["cht_flux_rel_err"] < 1e-7
    v7 = ap.run_v7_multiphysics_sciml_benchmarks(False, 4)
    assert (
        v7["clsvof_laplace_rel_err"] < 0.045
        and v7["ibm_drag_reduction_pct"] > 50.0
        and v7["cheb_amg_speedup"] > 8.5
        and v7["fno2d_speedup"] > 15.0
        and v7["topopt_compliance_drop_pct"] > 60.0
    )
    v8 = ap.run_v8_exascale_benchmarks(False, 4)
    assert (
        v8["amr_error_drop_factor"] > 2.2
        and v8["p1_rad_enhancement_ratio"] > 2.5
        and v8["p1_rad_balance_err"] < 1e-10
        and v8["mhd_ha8_rel_l2_err"] < 0.01
        and v8["dg_p2_order"] > 2.85
        and v8["mixed_fp32_fp64_parity"] < 1e-11
    )

    # Verify editable 14pt DOCX MD5 parity, zero #000000, and plain author names
    docx_src = os.path.join(ROOT, "report", "AnuPravaha_X_IEEEtran.docx")
    docx_root = os.path.join(ROOT, "AnuPravaha_X_IEEEtran.docx")
    assert os.path.isfile(docx_src) and os.path.isfile(docx_root)
    with open(docx_src, "rb") as f1, open(docx_root, "rb") as f2:
        assert hashlib.md5(f1.read()).hexdigest() == hashlib.md5(f2.read()).hexdigest()
    with zipfile.ZipFile(docx_root, "r") as zf:
        doc_xml = zf.read("word/document.xml").decode("utf-8")
        assert "Arpan Nishu" in doc_xml and "Nanda Kishore" in doc_xml
        import xml.etree.ElementTree as ET
        docx_plain = "".join(ET.fromstring(doc_xml).itertext())
        assert "^" not in docx_plain and "e-0" not in docx_plain, "Raw ASCII exponent or scientific float in DOCX"
        for bad in BANNED_META_PHRASES:
            assert bad not in doc_xml.lower(), f"Banned phrase '{bad}' in DOCX"
        for name in zf.namelist():
            if name.endswith(".xml"):
                xml_txt = zf.read(name).decode("utf-8")
                assert "000000" not in xml_txt, f"Pure black 000000 found in DOCX {name}"

    # Verify Presentation PPTX & PDF plain author tags
    pptx_src = os.path.join(ROOT, "presentation", "AnuPravaha_X_Presentation.pptx")
    pptx_root = os.path.join(ROOT, "AnuPravaha_X_Presentation.pptx")
    assert os.path.isfile(pptx_src) and os.path.isfile(pptx_root)
    with open(pptx_src, "rb") as f1, open(pptx_root, "rb") as f2:
        assert hashlib.md5(f1.read()).hexdigest() == hashlib.md5(f2.read()).hexdigest()
    with zipfile.ZipFile(pptx_root, "r") as zp:
        s1_xml = zp.read("ppt/slides/slide1.xml").decode("utf-8")
        assert "Arpan Nishu" in s1_xml and "Nanda Kishore" in s1_xml
        for role_ban in ("PRESENTED BY", "SUPERVISOR", "FIRST AUTHOR", "SECOND AUTHOR", "CORRESPONDING AUTHOR"):
            assert role_ban not in s1_xml.upper(), f"Banned role label '{role_ban}' on Slide 1"

    # Verify Web Studio HTML
    web_html = os.path.join(ROOT, "web_studio", "index.html")
    assert os.path.isfile(web_html)
    html_txt = open(web_html, encoding="utf-8").read()
    assert "#000000" not in html_txt.lower(), "Pure black #000000 forbidden in Web Studio HTML"
    assert "canvas3d" in html_txt and "AnuPravaha_X_All_Documents.pdf" in html_txt
    for bad in BANNED_META_PHRASES:
        assert bad not in html_txt.lower(), f"Banned phrase '{bad}' in Web Studio HTML"

    # Verify ISO A0 Research Poster
    poster_src = os.path.join(ROOT, "poster", "AnuPravaha_X_A0_Research_Poster.pdf")
    poster_root = os.path.join(ROOT, "AnuPravaha_X_A0_Research_Poster.pdf")
    assert os.path.isfile(poster_src) and os.path.isfile(poster_root)
    with open(poster_src, "rb") as f1, open(poster_root, "rb") as f2:
        assert hashlib.md5(f1.read()).hexdigest() == hashlib.md5(f2.read()).hexdigest()
    pdoc = fitz.open(poster_root)
    assert len(pdoc) == 1
    ppage = pdoc[0]
    assert abs(ppage.rect.width - 3370.39) < 2.0 and abs(ppage.rect.height - 2383.94) < 2.0
    poster_txt = ppage.get_text("text")
    for bad in BANNED_META_PHRASES:
        assert bad not in poster_txt.lower(), f"Banned phrase '{bad}' on A0 Poster"
    for b in ppage.get_text("dict").get("blocks", []):
        for l in b.get("lines", []):
            for s in l.get("spans", []):
                if s.get("text", "").strip():
                    assert s["size"] >= 24.5, f"Sub-24.5pt poster text: {s['text']}"
                    assert s["color"] != 0, f"Pure black #000000 poster text: {s['text']}"
    pdoc.close()

    # Verify Combined Bookmarked Master PDF & Absence of Legacy Dossier/Letter Files
    comb_pdf = os.path.join(ROOT, "AnuPravaha_X_All_Documents.pdf")
    assert os.path.isfile(comb_pdf) and os.path.getsize(comb_pdf) > 2_000_000
    cdoc = fitz.open(comb_pdf)
    assert len(cdoc) >= 50, f"Unexpectedly short Combined PDF: {len(cdoc)} pages"
    assert len(cdoc.get_toc()) >= 7, f"Missing bookmarks in Combined PDF: {cdoc.get_toc()}"
    comb_txt = "\n".join(pg.get_text("text") for pg in cdoc)
    assert "Arpan Nishu" in comb_txt and "Nanda Kishore" in comb_txt
    for bad in BANNED_META_PHRASES:
        assert bad not in comb_txt.lower(), f"Banned phrase '{bad}' inside Combined PDF"
    cdoc.close()

    for legacy in (
        "AnuPravaha_X_Parallel_Multiphysics_Dossier.pdf",
        "AnuPravaha_X_Parallel_Multiphysics_Dossier.docx",
        "AnuPravaha_X_Meeting_Deck_Prof_Amaresh_Dalal.pptx",
        "AnuPravaha_X_A0_Showcase_Poster_Prof_Amaresh_Dalal.pdf",
        "EMAIL_TO_PROF_AMARESH_DALAL.md",
    ):
        assert not os.path.exists(os.path.join(ROOT, legacy)), f"Legacy file still present: {legacy}"

    # Verify SHA256SUMS.txt byte parity
    sha_file = os.path.join(ROOT, "SHA256SUMS.txt")
    assert os.path.isfile(sha_file)
    lines = [ln.strip() for ln in open(sha_file, encoding="utf-8") if ln.strip()]
    assert len(lines) >= 8
    for ln in lines:
        expected_hash, rel_path = ln.split(None, 1)
        rel_path = rel_path.lstrip("*")
        fp = os.path.join(ROOT, rel_path)
        assert os.path.isfile(fp), f"Missing checksummed file: {rel_path}"
        actual_hash = hashlib.sha256(open(fp, "rb").read()).hexdigest()
        assert actual_hash == expected_hash, f"SHA-256 mismatch for {rel_path}"
