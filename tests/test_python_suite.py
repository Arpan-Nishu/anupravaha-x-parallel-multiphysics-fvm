import csv
import hashlib
import os
import sys
import zipfile
import fitz  # PyMuPDF
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RESULTS_DIR = os.path.join(ROOT, "results")
FIGURES_DIR = os.path.join(ROOT, "figures")
REPORT_PDF = os.path.join(ROOT, "report", "AnuPravaha_X_Parallel_Multiphysics_Dossier.pdf")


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


def test_publication_figures_geometry_typography_and_palette():
    expected_figs = [
        "fig1_mms_hybrid_convergence.pdf",
        "fig2_ghia_and_de_dalal_benchmarks.pdf",
        "fig3_ehd_and_battery_pcm_multiphysics.pdf",
        "fig4_parallel_scaling_and_architecture.pdf",
        "fig5_v6_gmres_piso_cht_3d_benchmarks.pdf",
        "fig6_v7_clsvof_auv_ibm_adjoint_topopt.pdf",
        "fig7_v8_mhd_hartmann_and_dg_p2_amr.pdf",
        "fig8_exascale_architecture_3d_cad_amr_pipeline.pdf",
    ]
    for fname in expected_figs:
        fpath = os.path.join(FIGURES_DIR, fname)
        assert os.path.exists(fpath), f"Missing figure PDF: {fpath}"
        doc = fitz.open(fpath)
        assert len(doc) == 1
        page = doc[0]
        assert abs(page.rect.width - 468.0) < 0.5, f"Width must be 468.0 pt, got {page.rect.width}"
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
        doc.close()


def test_compiled_technical_dossier_pdf_rigor():
    assert os.path.exists(REPORT_PDF), f"Missing compiled dossier PDF: {REPORT_PDF}"
    doc = fitz.open(REPORT_PDF)
    assert len(doc) >= 6, f"Expected multi-page technical dossier, got {len(doc)} pages"
    p1_text = doc[0].get_text("text")
    p2_text = doc[1].get_text("text")
    assert "AnuPravaha" in p1_text
    assert "Abstract" not in p1_text, "Page 1 must be dedicated title/author cover page"
    assert "Abstract" in p2_text and "Index Terms" in p2_text, "Abstract & Index Terms must start on Page 2"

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

    root_pdf = os.path.join(ROOT, "AnuPravaha_X_Parallel_Multiphysics_Dossier.pdf")
    assert os.path.exists(root_pdf), "Missing root-synced PDF dossier"
    with open(REPORT_PDF, "rb") as f1, open(root_pdf, "rb") as f2:
        assert hashlib.md5(f1.read()).hexdigest() == hashlib.md5(f2.read()).hexdigest()


def test_100_repo_ecosystem_c_api_docx_presentation_and_web_studio():
    comp_dir = os.path.join(ROOT, "companion_solvers")
    assert os.path.isdir(comp_dir)
    comp_repos = sorted([d for d in os.listdir(comp_dir) if d.startswith("anupravaha-")])
    assert len(comp_repos) == 99, f"Expected 99 companion solvers (+1 root = 100), got {len(comp_repos)}"
    for slug in comp_repos:
        csv_p = os.path.join(comp_dir, slug, "results", "benchmark_metrics.csv")
        assert os.path.isfile(csv_p), f"Missing benchmark CSV in companion_solvers/{slug}"

    repos_dir = os.path.join(ROOT, "github_repos")
    if os.path.isdir(repos_dir):
        sub_repos = sorted([d for d in os.listdir(repos_dir) if d.startswith("anupravaha-")])
        assert len(sub_repos) == 99, f"Expected 99 sub-repos (+1 root = 100), got {len(sub_repos)}"
        for slug in sub_repos:
            csv_p = os.path.join(repos_dir, slug, "results", "benchmark_metrics.csv")
            tag_p = os.path.join(repos_dir, slug, ".git", "refs", "tags", "v1.0.0")
            assert os.path.isfile(csv_p), f"Missing benchmark CSV in {slug}"
            assert os.path.isfile(tag_p), f"Missing git v1.0.0 tag in {slug}"

    # Verify zero-copy Python ctypes C-ABI bindings to compiled libanupravaha.dylib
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

    # Verify editable 14pt Royal Academic DOCX MD5 parity & zero #000000 in OOXML
    docx_src = os.path.join(ROOT, "report", "AnuPravaha_X_Parallel_Multiphysics_Dossier.docx")
    docx_root = os.path.join(ROOT, "AnuPravaha_X_Parallel_Multiphysics_Dossier.docx")
    assert os.path.isfile(docx_src) and os.path.isfile(docx_root)
    with open(docx_src, "rb") as f1, open(docx_root, "rb") as f2:
        assert hashlib.md5(f1.read()).hexdigest() == hashlib.md5(f2.read()).hexdigest()
    with zipfile.ZipFile(docx_root, "r") as zf:
        for name in zf.namelist():
            if name.endswith(".xml"):
                xml_txt = zf.read(name).decode("utf-8")
                assert "000000" not in xml_txt, f"Pure black 000000 found in DOCX {name}"

    pptx_src = os.path.join(ROOT, "presentation", "AnuPravaha_X_Meeting_Deck_Prof_Amaresh_Dalal.pptx")
    pptx_root = os.path.join(ROOT, "AnuPravaha_X_Meeting_Deck_Prof_Amaresh_Dalal.pptx")
    assert os.path.isfile(pptx_src) and os.path.isfile(pptx_root)
    with open(pptx_src, "rb") as f1, open(pptx_root, "rb") as f2:
        assert hashlib.md5(f1.read()).hexdigest() == hashlib.md5(f2.read()).hexdigest()

    web_html = os.path.join(ROOT, "web_studio", "index.html")
    assert os.path.isfile(web_html)
    with open(web_html, "r", encoding="utf-8") as f:
        html_txt = f.read()
    assert "#000000" not in html_txt.lower(), "Pure black #000000 forbidden in Web Studio HTML"
    assert "anupravaha-99-master-100-repo-exascale-cfd-audit-hub" in html_txt

    poster_src = os.path.join(ROOT, "poster", "AnuPravaha_X_A0_Showcase_Poster_Prof_Amaresh_Dalal.pdf")
    poster_root = os.path.join(ROOT, "AnuPravaha_X_A0_Showcase_Poster_Prof_Amaresh_Dalal.pdf")
    assert os.path.isfile(poster_src) and os.path.isfile(poster_root)
    with open(poster_src, "rb") as f1, open(poster_root, "rb") as f2:
        assert hashlib.md5(f1.read()).hexdigest() == hashlib.md5(f2.read()).hexdigest()
    pdoc = fitz.open(poster_root)
    assert len(pdoc) == 1
    ppage = pdoc[0]
    assert abs(ppage.rect.width - 3370.39) < 2.0 and abs(ppage.rect.height - 2383.94) < 2.0
    for b in ppage.get_text("dict").get("blocks", []):
        for l in b.get("lines", []):
            for s in l.get("spans", []):
                if s.get("text", "").strip():
                    assert s["size"] >= 23.9, f"Sub-24pt poster text: {s['text']}"
                    assert s["color"] != 0, f"Pure black #000000 poster text: {s['text']}"
    pdoc.close()
