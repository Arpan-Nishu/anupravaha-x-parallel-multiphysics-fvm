#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#include "anupravaha/mesh.hpp"
#include "anupravaha/parallel.hpp"
#include "anupravaha/linalg.hpp"
#include "anupravaha/gradient.hpp"
#include "anupravaha/amg_adjoint.hpp"
#include "anupravaha/amr_dg_mhd_rad.hpp"
#include "anupravaha/clsvof_ibm_fno.hpp"
#include "anupravaha/fvm_scalar.hpp"
#include "anupravaha/gmsh_io_3d_flow.hpp"
#include "anupravaha/krylov_piso_cht.hpp"
#include "anupravaha/navier_stokes.hpp"
#include "anupravaha/multiphysics.hpp"
#include "anupravaha/mit_frontier.hpp"
#include "anupravaha/mesh3d.hpp"

#define ASSERT_TRUE(cond, msg)                                                      \
    do {                                                                            \
        if (!(cond)) {                                                              \
            std::cerr << "[FAIL] " << __FUNCTION__ << ":" << __LINE__ << " -> "     \
                      << (msg) << "\n";                                             \
            std::exit(1);                                                           \
        }                                                                           \
    } while (0)

#define ASSERT_NEAR(val, ref, tol, msg)                                             \
    do {                                                                            \
        double _d = std::fabs((val) - (ref));                                       \
        if (_d > (tol) || std::isnan(_d)) {                                         \
            std::cerr << "[FAIL] " << __FUNCTION__ << ":" << __LINE__ << " -> "     \
                      << (msg) << " (got " << (val) << ", expected " << (ref)       \
                      << ", diff " << _d << " > tol " << (tol) << ")\n";            \
            std::exit(1);                                                           \
        }                                                                           \
    } while (0)

namespace {

void test_hybrid_box_gcl_and_non_orthogonality() {
    using namespace anupravaha;
    // Skewed 12x10 mixed Triangle + Quadrilateral unstructured mesh
    HybridMesh mesh = HybridMesh::build_hybrid_box(12, 10, 1.0, 1.0, 0.12);

    ASSERT_TRUE(mesh.num_triangles > 0 && mesh.num_quads > 0,
                "Mesh must contain both Triangles and Quadrilaterals");
    ASSERT_TRUE(static_cast<int>(mesh.cells.size()) == mesh.num_triangles + mesh.num_quads,
                "Total cells must equal num_triangles + num_quads");

    double total_area = 0.0;
    double max_gcl_err = 0.0;
    for (size_t c = 0; c < mesh.cells.size(); ++c) {
        ASSERT_TRUE(mesh.cells[c].volume > 0.0, "Cell volume must be strictly positive");
        total_area += mesh.cells[c].volume;

        Vec2 gcl_sum{0.0, 0.0};
        for (size_t k = 0; k < mesh.cells[c].faces.size(); ++k) {
            int fid = mesh.cells[c].faces[k];
            double sign = mesh.cells[c].face_signs[k];
            gcl_sum.x += sign * mesh.faces[fid].area_vec.x;
            gcl_sum.y += sign * mesh.faces[fid].area_vec.y;
        }
        double err = std::hypot(gcl_sum.x, gcl_sum.y);
        if (err > max_gcl_err) max_gcl_err = err;
    }

    ASSERT_NEAR(total_area, 1.0, 1e-12, "Total hybrid mesh area must equal 1.0");
    ASSERT_TRUE(max_gcl_err < 1e-13, "Geometric Conservation Law violated on skewed hybrid mesh");

    // Verify over-relaxed orthogonal decomposition S_f = E_f + T_f on every interior face
    int skewed_faces = 0;
    for (const auto& f : mesh.faces) {
        if (!f.is_boundary) {
            double d_dot_S = dot(f.d_PN, f.area_vec);
            ASSERT_TRUE(d_dot_S > 0.0, "Interior face must have positive d_PN . S_f");
            ASSERT_NEAR(f.E_vec.x + f.T_vec.x, f.area_vec.x, 1e-13, "E_f.x + T_f.x != S_f.x");
            ASSERT_NEAR(f.E_vec.y + f.T_vec.y, f.area_vec.y, 1e-13, "E_f.y + T_f.y != S_f.y");
            if (norm(f.T_vec) > 1e-6) ++skewed_faces;
        }
    }
    ASSERT_TRUE(skewed_faces > 20, "Perturbed hybrid mesh must exhibit genuine non-orthogonal faces");
    std::cout << "[PASS] test_hybrid_box_gcl_and_non_orthogonality (cells="
              << mesh.cells.size() << ", tri=" << mesh.num_triangles
              << ", quad=" << mesh.num_quads << ", max_GCL=" << max_gcl_err << ")\n";
}

void test_square_cylinder_enclosure_topology_and_vtk() {
    using namespace anupravaha;
    // De & Dalal (2006) outer [0,1]^2 enclosure with inner concentric 0.25x0.25 heated square cylinder
    HybridMesh mesh = HybridMesh::build_square_cylinder_enclosure(20, 0.25);
    ASSERT_TRUE(mesh.num_triangles > 0 && mesh.num_quads > 0,
                "Cylinder-enclosure mesh must be mixed Tri+Quad");

    double area = 0.0;
    for (const auto& c : mesh.cells) area += c.volume;
    ASSERT_NEAR(area, 1.0 - 0.25 * 0.25, 1e-12,
                "Excised square cylinder fluid area must equal 1 - s^2 = 0.9375");

    int inner_faces = 0, outer_faces = 0;
    for (const auto& f : mesh.faces) {
        if (f.is_boundary) {
            if (f.bc_tag == BCTag::InnerHotCylinder) ++inner_faces;
            else ++outer_faces;
        }
    }
    ASSERT_TRUE(inner_faces >= 16 && outer_faces >= 60,
                "Both inner hot cylinder and outer cold wall boundary patches must exist");

    std::vector<double> dummy_scalar(mesh.cells.size(), 1.0);
    std::string vtk_path = "results/test_hybrid_mesh.vtk";
    mesh.write_vtk(vtk_path, {{"T", dummy_scalar}}, {});
    std::ifstream ifs(vtk_path);
    ASSERT_TRUE(ifs.good(), "VTK unstructured grid output must be written cleanly");
    std::string content((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    ASSERT_TRUE(content.find("DATASET UNSTRUCTURED_GRID") != std::string::npos,
                "VTK header must specify DATASET UNSTRUCTURED_GRID");
    std::cout << "[PASS] test_square_cylinder_enclosure_topology_and_vtk (cells="
              << mesh.cells.size() << ", inner_faces=" << inner_faces << ")\n";
}

}  // namespace

namespace {

void test_parallel_pool_and_subdomain_halo_exchange() {
    using namespace anupravaha;
    ThreadPool pool1(1);
    ThreadPool pool4(4);

    const int N = 10000;
    std::vector<double> a(N), b(N);
    pool4.parallel_for(N, [&](int i) {
        a[i] = std::sin(0.01 * i);
        b[i] = std::cos(0.01 * i);
    });
    double d1 = pool1.parallel_reduce_sum(N, [&](int i) { return a[i] * b[i]; });
    double d4 = pool4.parallel_reduce_sum(N, [&](int i) { return a[i] * b[i]; });
    ASSERT_NEAR(d1, d4, 1e-12, "1-thread and 4-thread parallel reduction must match");

    HybridMesh mesh = HybridMesh::build_hybrid_box(24, 24, 1.0, 1.0, 0.10);
    DomainPartition part = DomainPartition::build_2d_partition(mesh, 4);
    ASSERT_TRUE(part.num_parts == 4 && part.edge_cuts > 0,
                "4-way partition must partition mesh with positive edge cuts");

    std::vector<double> global_phi(mesh.cells.size());
    for (size_t c = 0; c < mesh.cells.size(); ++c) {
        global_phi[c] = 2.5 * mesh.cells[c].centroid.x - 1.3 * mesh.cells[c].centroid.y + 0.7;
    }
    auto sub_buffers = part.extract_local_with_halos(global_phi);
    part.exchange_halos(sub_buffers);

    // Verify every subdomain's halo values exactly match owner subdomain values
    for (int p = 0; p < part.num_parts; ++p) {
        const auto& sp = part.subdomains[p];
        for (size_t h = 0; h < sp.halo_global_cells.size(); ++h) {
            int gcid = sp.halo_global_cells[h];
            double got = sub_buffers[p][sp.owned_cells.size() + h];
            ASSERT_NEAR(got, global_phi[gcid], 1e-14,
                        "Halo cell value after exchange must equal owner global value");
        }
    }
    std::cout << "[PASS] test_parallel_pool_and_subdomain_halo_exchange (parts=4, edge_cuts="
              << part.edge_cuts << ")\n";
}

void test_parallel_csr_pcg_and_bicgstab() {
    using namespace anupravaha;
    ThreadPool pool4(4);
    const int n = 400;
    CSRBuilder builder(n);
    std::vector<double> x_exact(n), rhs_sym(n, 0.0), rhs_unsym(n, 0.0);
    for (int i = 0; i < n; ++i) x_exact[i] = std::sin(0.05 * (i + 1));

    // Symmetric diagonally dominant matrix for PCG
    for (int i = 0; i < n; ++i) {
        builder.add(i, i, 4.0);
        if (i > 0) builder.add(i, i - 1, -1.0);
        if (i + 1 < n) builder.add(i, i + 1, -1.0);
        if (i >= 20) builder.add(i, i - 20, -0.8);
        if (i + 20 < n) builder.add(i, i + 20, -0.8);
    }
    CSRMatrix A_sym = builder.finalize();
    A_sym.spmv(x_exact, rhs_sym, pool4);

    std::vector<double> x_pcg(n, 0.0);
    auto st_pcg = solve_pcg(A_sym, rhs_sym, x_pcg, 1e-11, 500, pool4);
    ASSERT_TRUE(st_pcg.converged && st_pcg.final_residual < 1e-10, "PCG must converge");
    for (int i = 0; i < n; ++i) {
        ASSERT_NEAR(x_pcg[i], x_exact[i], 1e-8, "PCG solution accuracy");
    }

    // Unsymmetric convection-diffusion style matrix for BiCGSTAB
    CSRBuilder b_unsym(n);
    for (int i = 0; i < n; ++i) {
        b_unsym.add(i, i, 5.0);
        if (i > 0) b_unsym.add(i, i - 1, -1.6);
        if (i + 1 < n) b_unsym.add(i, i + 1, -0.7);
        if (i >= 20) b_unsym.add(i, i - 20, -1.3);
        if (i + 20 < n) b_unsym.add(i, i + 20, -0.5);
    }
    CSRMatrix A_unsym = b_unsym.finalize();
    A_unsym.spmv(x_exact, rhs_unsym, pool4);

    std::vector<double> x_bi(n, 0.0);
    auto st_bi = solve_bicgstab(A_unsym, rhs_unsym, x_bi, 1e-11, 500, pool4);
    ASSERT_TRUE(st_bi.converged && st_bi.final_residual < 1e-10, "BiCGSTAB must converge");
    for (int i = 0; i < n; ++i) {
        ASSERT_NEAR(x_bi[i], x_exact[i], 1e-8, "BiCGSTAB solution accuracy");
    }
    std::cout << "[PASS] test_parallel_csr_pcg_and_bicgstab (PCG iters=" << st_pcg.iterations
              << ", BiCGSTAB iters=" << st_bi.iterations << ")\n";
}

void test_wlsq_gradient_linear_exactness_on_skewed_hybrid_mesh() {
    using namespace anupravaha;
    ThreadPool pool4(4);
    HybridMesh mesh = HybridMesh::build_hybrid_box(16, 16, 1.0, 1.0, 0.14);
    WLSQGradient wlsq(mesh);

    std::vector<double> phi(mesh.cells.size());
    for (size_t c = 0; c < mesh.cells.size(); ++c) {
        const Vec2& p = mesh.cells[c].centroid;
        phi[c] = 1.7 - 2.3 * p.x + 4.1 * p.y;
    }
    std::vector<Vec2> grad(mesh.cells.size());
    wlsq.compute(phi, grad, pool4);

    double max_err = 0.0;
    for (size_t c = 0; c < mesh.cells.size(); ++c) {
        double err = std::hypot(grad[c].x - (-2.3), grad[c].y - 4.1);
        if (err > max_err) max_err = err;
    }
    ASSERT_TRUE(max_err < 1e-12,
                "WLSQ gradient must reconstruct linear fields to machine precision on skewed Tri+Quad");
    std::cout << "[PASS] test_wlsq_gradient_linear_exactness_on_skewed_hybrid_mesh (max_err="
              << max_err << ")\n";
}

void test_mms_second_order_convergence_on_skewed_hybrid_mesh() {
    using namespace anupravaha;
    ThreadPool pool(4);
    std::vector<int> resolutions = {12, 24, 48};
    auto mms_corr = run_mms_convergence_study(resolutions, 0.14, true, pool);
    auto mms_uncorr = run_mms_convergence_study(resolutions, 0.14, false, pool);

    ASSERT_TRUE(mms_corr.size() == 3 && mms_uncorr.size() == 3, "MMS must return 3 levels");
    double order_fine = mms_corr.back().order_l2;
    ASSERT_TRUE(order_fine >= 1.90 && order_fine <= 2.25,
                "Non-orthogonal skewness-corrected MMS must achieve ~2nd-order L2 convergence");
    ASSERT_TRUE(mms_corr.back().l2_error < 0.65 * mms_uncorr.back().l2_error,
                "Over-relaxed non-orthogonal cross-diffusion correction must reduce error on skewed mesh");
    std::cout << "[PASS] test_mms_second_order_convergence_on_skewed_hybrid_mesh (p_L2="
              << order_fine << ", E_corr=" << mms_corr.back().l2_error
              << ", E_uncorr=" << mms_uncorr.back().l2_error << ")\n";
}

void test_lid_driven_cavity_ghia_re100() {
    using namespace anupravaha;
    ThreadPool pool(4);
    HybridMesh mesh = HybridMesh::build_hybrid_box(32, 32, 1.0, 1.0, 0.04);
    CavityResult res = solve_lid_driven_cavity(mesh, 100.0, 450, 1e-6, pool);
    ASSERT_TRUE(res.ghia_u_rmse < 0.025 && res.ghia_v_rmse < 0.025,
                "Rhie-Chow SIMPLE on hybrid Tri+Quad mesh must match Ghia et al. (1982) Re=100");
    std::cout << "[PASS] test_lid_driven_cavity_ghia_re100 (u_RMSE=" << res.ghia_u_rmse
              << ", v_RMSE=" << res.ghia_v_rmse << ", iters=" << res.outer_iters << ")\n";
}

void test_natural_convection_heated_square_cylinder_de_dalal() {
    using namespace anupravaha;
    ThreadPool pool(4);
    HybridMesh mesh = HybridMesh::build_square_cylinder_enclosure(24, 0.25);
    auto r3 = solve_natural_convection_cylinder(mesh, 1e3, 0.71, 350, 1e-5, pool);
    auto r4 = solve_natural_convection_cylinder(mesh, 1e4, 0.71, 450, 1e-5, pool);
    auto r5 = solve_natural_convection_cylinder(mesh, 1e5, 0.71, 550, 1e-5, pool);

    ASSERT_TRUE(r3.nu_hot > 3.5 && r3.nu_hot < 8.5,
                "Conduction-dominated Ra=1e3 cylinder Nusselt number must lie in physical range");
    ASSERT_TRUE(r4.nu_hot > r3.nu_hot && r5.nu_hot > r4.nu_hot + 0.8,
                "Nusselt number must increase strictly with Rayleigh number (Ra=1e3 < 1e4 < 1e5)");
    ASSERT_TRUE(r5.energy_balance_rel_err < 0.03,
                "Steady global heat balance |Q_hot - Q_cold|/Q_hot must be within 3%");
    std::cout << "[PASS] test_natural_convection_heated_square_cylinder_de_dalal (Nu_1e3="
              << r3.nu_hot << ", Nu_1e4=" << r4.nu_hot << ", Nu_1e5=" << r5.nu_hot
              << ", balance_err=" << r5.energy_balance_rel_err << ")\n";
}

void test_leaky_dielectric_ehd_taylor_regimes() {
    using namespace anupravaha;
    ThreadPool pool(4);
    HybridMesh mesh = HybridMesh::build_hybrid_box(36, 36, 1.0, 1.0, 0.03);

    // Prolate-circulation regime: R = 5.0 > S = 2.0 (Taylor discriminating function Phi_T > 0)
    EHDResult prolate = solve_leaky_dielectric_ehd(mesh, 5.0, 2.0, 1.0, 0.20, pool);
    // Oblate-circulation regime: R = 0.2 < S = 2.0 (Taylor discriminating function Phi_T < 0)
    EHDResult oblate = solve_leaky_dielectric_ehd(mesh, 0.2, 2.0, 1.0, 0.20, pool);

    ASSERT_TRUE(prolate.core_field_rel_err < 0.06 && oblate.core_field_rel_err < 0.06,
                "Harmonic-conductivity unstructured FVM interior droplet E-field must match analytical cylinder law");
    ASSERT_TRUE(prolate.taylor_phi > 0.0 && oblate.taylor_phi < 0.0,
                "Taylor (1966) discriminating function signs must separate prolate vs oblate regimes");
    ASSERT_TRUE(prolate.pole_radial_vel > 0.0 && oblate.pole_radial_vel < 0.0,
                "Taylor quadrupole circulation must reverse from pole-ward (R>S) to equator-ward (R<S)");
    std::cout << "[PASS] test_leaky_dielectric_ehd_taylor_regimes (E_err_pro="
              << prolate.core_field_rel_err << ", v_pole_pro=" << prolate.pole_radial_vel
              << ", v_pole_obl=" << oblate.pole_radial_vel << ")\n";
}

void test_hybrid_battery_pcm_enthalpy_porosity_cooling() {
    using namespace anupravaha;
    ThreadPool pool(4);
    HybridMesh mesh = HybridMesh::build_hybrid_box(28, 28, 0.040, 0.040, 0.03);

    BatteryPCMResult dry = solve_battery_pcm_cooling(mesh, BatteryCoolingMode::DrySensibleAir,
                                                     300.0, 10.0, pool);
    BatteryPCMResult pcm = solve_battery_pcm_cooling(mesh, BatteryCoolingMode::PurePCM,
                                                     300.0, 10.0, pool);
    BatteryPCMResult hyb = solve_battery_pcm_cooling(mesh, BatteryCoolingMode::HybridPCMLiquid,
                                                     300.0, 10.0, pool);

    ASSERT_TRUE(dry.peak_temp_K > pcm.peak_temp_K + 3.0,
                "PCM latent heat melting must clamp peak Li-ion cell temperature by > 3 K vs dry air");
    ASSERT_TRUE(pcm.peak_temp_K > hyb.peak_temp_K + 0.8,
                "Hybrid PCM + liquid microchannel cooling must reduce peak cell temperature below pure PCM");
    ASSERT_TRUE(pcm.mean_melt_fraction > 0.05 && pcm.mean_melt_fraction < 0.99,
                "PCM jacket must undergo active solid-liquid phase change during 3C discharge");
    std::cout << "[PASS] test_hybrid_battery_pcm_enthalpy_porosity_cooling (T_dry="
              << dry.peak_temp_K << " K, T_pcm=" << pcm.peak_temp_K
              << " K, T_hybrid=" << hyb.peak_temp_K
              << " K, melt_frac=" << hyb.mean_melt_fraction << ")\n";
}

void test_rcm_bandwidth_compression_on_hybrid_unstructured_mesh() {
    using namespace anupravaha;
    // Build a scrambled-ordering hybrid mesh check: RCM reduces CSR bandwidth vs spatial scramble
    HybridMesh mesh = HybridMesh::build_square_cylinder_enclosure(28, 0.25);
    RCMResult rcm = compute_rcm_reordering(mesh);
    ASSERT_TRUE(static_cast<int>(rcm.perm.size()) == static_cast<int>(mesh.cells.size()),
                "RCM permutation must be a bijection over all hybrid cells");
    ASSERT_TRUE(rcm.rcm_bandwidth < 0.65 * rcm.original_bandwidth,
                "Reverse Cuthill-McKee must significantly compress unstructured CSR matrix bandwidth");
    std::cout << "[PASS] test_rcm_bandwidth_compression_on_hybrid_unstructured_mesh (orig_bw="
              << rcm.original_bandwidth << " -> rcm_bw=" << rcm.rcm_bandwidth << ")\n";
}

void test_dual_autodiff_differentiable_unstructured_fvm_sensitivity() {
    using namespace anupravaha;
    HybridMesh mesh = HybridMesh::build_hybrid_box(16, 16, 1.0, 1.0, 0.12);
    // Differentiate total wall heat flux J(gamma) w.r.t. thermal conductivity gamma via C++20 Dual<double>
    double gamma0 = 0.25;
    DiffFVMResult ad = solve_differentiable_thermal_fvm(mesh, gamma0);
    // Verify forward-mode Dual sensitivity against central finite difference O(eps^2)
    double eps = 1e-6;
    DiffFVMResult fp = solve_differentiable_thermal_fvm(mesh, gamma0 + eps);
    DiffFVMResult fm = solve_differentiable_thermal_fvm(mesh, gamma0 - eps);
    double fd_dJ = (fp.objective_J - fm.objective_J) / (2.0 * eps);
    double rel_err = std::fabs(ad.dJ_dgamma - fd_dJ) / std::max(std::fabs(fd_dJ), 1e-12);
    ASSERT_TRUE(rel_err < 1e-8,
                "C++20 Dual<double> differentiable unstructured FVM sensitivity must match exact derivative");
    std::cout << "[PASS] test_dual_autodiff_differentiable_unstructured_fvm_sensitivity (dJ/dgamma="
              << ad.dJ_dgamma << ", rel_err=" << rel_err << ")\n";
}

void test_venkatakrishnan_muscl_compressible_sod_shock_tube() {
    using namespace anupravaha;
    SodShockResult sod = solve_muscl_venkatakrishnan_sod(240, 0.20);
    ASSERT_TRUE(sod.density_l1_err < 0.035 && sod.min_density > 0.12 && sod.max_density <= 1.001,
                "2nd-order Venkatakrishnan-limited HLL MUSCL Euler solver must capture Sod shock without overshoot");
    std::cout << "[PASS] test_venkatakrishnan_muscl_compressible_sod_shock_tube (rho_L1_err="
              << sod.density_l1_err << ", min_rho=" << sod.min_density
              << ", max_rho=" << sod.max_density << ")\n";
}

void test_3d_hybrid_wedge_hex_gcl_wlsq_and_mms() {
    using namespace anupravaha;
    ThreadPool pool(4);
    // True 3D mixed Wedge/Prism (VTK_WEDGE=13) + Hexahedron (VTK_HEXAHEDRON=12) skewed 3D mesh
    HybridMesh3D m3 = HybridMesh3D::build_hybrid_box_3d(8, 8, 8, 1.0, 1.0, 1.0, 0.10);
    ASSERT_TRUE(m3.num_wedges > 0 && m3.num_hexes > 0,
                "3D hybrid mesh must contain both 3D Wedge prisms and Hexahedra");
    ASSERT_NEAR(m3.total_volume(), 1.0, 1e-12, "3D hybrid mesh total volume must equal 1.0");
    ASSERT_TRUE(m3.max_gcl_residual() < 1e-13,
                "3D Geometric Conservation Law sum_f S_f = (0,0,0) must hold to machine precision");

    // 3D WLSQ exact linear gradient reconstruction on skewed 3D hybrid cells
    double max_grad_err = m3.verify_linear_wlsq_exactness(pool);
    ASSERT_TRUE(max_grad_err < 1e-12,
                "3D CSR-precomputed WLSQ must reconstruct 3D linear fields to machine precision");

    // 3D Non-Orthogonal Skewed Hybrid FVM MMS 2nd-order spatial convergence (N = 6 -> 12)
    MMS3DResult r6 = solve_3d_hybrid_mms(6, 0.10, pool);
    MMS3DResult r12 = solve_3d_hybrid_mms(12, 0.10, pool, "results/hybrid_3d_mms_field.vtk");
    double order3d = std::log(r6.l2_error / r12.l2_error) / std::log(r6.h / r12.h);
    ASSERT_TRUE(order3d >= 1.88 && order3d <= 2.20,
                "3D skewed hybrid unstructured FVM must achieve ~2nd-order MMS convergence");
    std::cout << "[PASS] test_3d_hybrid_wedge_hex_gcl_wlsq_and_mms (3D_cells="
              << r12.num_cells << ", max_GCL3D=" << m3.max_gcl_residual()
              << ", WLSQ3D_err=" << max_grad_err << ", p_3D=" << order3d << ")\n";
}

void test_unstructured_amg_pcg_iteration_reduction() {
    using namespace anupravaha;
    ThreadPool pool(4);
    HybridMesh mesh = HybridMesh::build_hybrid_box(40, 40, 1.0, 1.0, 0.12);
    int nc = static_cast<int>(mesh.cells.size());
    CSRBuilder bld(nc);
    std::vector<double> rhs(nc, 0.0);
    for (int f = 0; f < static_cast<int>(mesh.faces.size()); ++f) {
        const auto& face = mesh.faces[f];
        int P = face.owner;
        if (!face.is_boundary) {
            int N = face.neighbor;
            double g = face.E_mag / std::max(face.dist_PN, 1e-12);
            bld.add(P, P, g);
            bld.add(N, N, g);
            bld.add(P, N, -g);
            bld.add(N, P, -g);
        } else {
            double g = face.E_mag / std::max(face.dist_PN, 1e-12);
            bld.add(P, P, g);
        }
    }
    for (int c = 0; c < nc; ++c) {
        rhs[c] = mesh.cells[c].volume *
                 std::sin(2.0 * M_PI * mesh.cells[c].centroid.x) *
                 std::sin(2.0 * M_PI * mesh.cells[c].centroid.y);
    }
    CSRMatrix A = bld.finalize();

    std::vector<double> x_jac(nc, 0.0), x_amg(nc, 0.0);
    LinearSolveStats st_jac = solve_pcg(A, rhs, x_jac, 1e-10, 800, pool);
    UnstructuredAMG amg = UnstructuredAMG::build(A);
    LinearSolveStats st_amg = solve_pcg_amg(A, amg, rhs, x_amg, 1e-10, 800, pool);

    ASSERT_TRUE(st_jac.converged && st_amg.converged,
                "Both Jacobi-PCG and AMG-PCG must converge on skewed unstructured Poisson matrix");
    ASSERT_TRUE(st_amg.iterations * 2 < st_jac.iterations,
                "Two-level Galerkin Aggregation AMG-PCG must cut unstructured iterations by > 2x");
    double diff = 0.0;
    for (int i = 0; i < nc; ++i) diff = std::max(diff, std::fabs(x_jac[i] - x_amg[i]));
    ASSERT_TRUE(diff < 1e-8, "AMG-PCG solution must match Jacobi-PCG solution");
    std::cout << "[PASS] test_unstructured_amg_pcg_iteration_reduction (cells=" << nc
              << ", coarse_aggs=" << amg.n_coarse << ", Jacobi_iters=" << st_jac.iterations
              << " -> AMG_iters=" << st_amg.iterations << ")\n";
}

void test_discrete_adjoint_matches_dual_autodiff_to_machine_precision() {
    using namespace anupravaha;
    ThreadPool pool(4);
    HybridMesh mesh = HybridMesh::build_hybrid_box(16, 16, 1.0, 1.0, 0.12);
    double gamma0 = 0.25;
    DiffFVMResult fwd_ad = solve_differentiable_thermal_fvm(mesh, gamma0);
    DiscreteAdjointResult adj = solve_unstructured_discrete_adjoint(mesh, gamma0, pool);

    double j_err = std::fabs(fwd_ad.objective_J - adj.objective_J);
    double sens_rel_err = std::fabs(fwd_ad.dJ_dgamma - adj.dJ_dgamma_global) /
                          std::max(std::fabs(fwd_ad.dJ_dgamma), 1e-12);
    ASSERT_TRUE(j_err < 1e-11 && sens_rel_err < 1e-10,
                "Unstructured Discrete Adjoint total sensitivity must match Dual<double> AD to < 1e-10");
    std::cout << "[PASS] test_discrete_adjoint_matches_dual_autodiff_to_machine_precision (dJ_AD="
              << fwd_ad.dJ_dgamma << ", dJ_Adj=" << adj.dJ_dgamma_global
              << ", rel_err=" << sens_rel_err << ")\n";
}

void test_arm64_neon_simd_ellpack_spmv_parity() {
    using namespace anupravaha;
    ThreadPool pool(4);
    HybridMesh mesh = HybridMesh::build_hybrid_box(32, 32, 1.0, 1.0, 0.10);
    int nc = static_cast<int>(mesh.cells.size());
    CSRBuilder bld(nc);
    std::vector<double> x(nc, 0.0);
    for (int c = 0; c < nc; ++c) {
        bld.add(c, c, 4.2);
        x[c] = std::cos(0.13 * c) + 0.5;
    }
    for (const auto& f : mesh.faces) {
        if (!f.is_boundary) {
            bld.add(f.owner, f.neighbor, -0.85);
            bld.add(f.neighbor, f.owner, -0.75);
        }
    }
    CSRMatrix csr = bld.finalize();
    ELLPACKMatrix ell = ELLPACKMatrix::from_csr(csr);
    std::vector<double> y_csr(nc, 0.0), y_simd(nc, 0.0);
    csr.spmv(x, y_csr, pool);
    ell.spmv_simd(x, y_simd, pool);

    double max_diff = 0.0;
    for (int i = 0; i < nc; ++i) max_diff = std::max(max_diff, std::fabs(y_csr[i] - y_simd[i]));
    ASSERT_TRUE(max_diff < 1e-14,
                "ARM64 NEON float64x2_t FMA SIMD ELLPACK SpMV must match CSR SpMV to machine precision");
    std::cout << "[PASS] test_arm64_neon_simd_ellpack_spmv_parity (cells=" << nc
              << ", padded_width=" << ell.max_nnz_per_row << ", max_diff=" << max_diff << ")\n";
}

void test_gmsh_msh2_cad_roundtrip_hybrid_import() {
    using namespace anupravaha;
    HybridMesh orig = HybridMesh::build_square_cylinder_enclosure(20, 0.25);
    std::string msh_path = "results/sample_hybrid_cad.msh";
    export_gmsh_msh2(orig, msh_path);
    HybridMesh loaded = import_gmsh_msh2(msh_path);

    ASSERT_TRUE(loaded.cells.size() == orig.cells.size(),
                "Gmsh .msh CAD importer must preserve exact hybrid cell count");
    ASSERT_TRUE(loaded.num_triangles == orig.num_triangles && loaded.num_quads == orig.num_quads,
                "Gmsh .msh CAD importer must preserve mixed triangle and quadrilateral counts");

    double area_orig = 0.0, area_load = 0.0, max_gcl = 0.0;
    for (const auto& c : orig.cells) area_orig += c.volume;
    for (const auto& c : loaded.cells) {
        area_load += c.volume;
        Vec2 s{0.0, 0.0};
        for (size_t k = 0; k < c.faces.size(); ++k) {
            s += loaded.faces[static_cast<size_t>(c.faces[k])].area_vec * c.face_signs[k];
        }
        max_gcl = std::max(max_gcl, norm(s));
    }
    ASSERT_NEAR(area_load, area_orig, 1e-11, "Imported Gmsh mesh must preserve exact domain area");
    ASSERT_TRUE(max_gcl < 1e-13, "Imported Gmsh hybrid mesh must satisfy GCL to machine precision");
    std::cout << "[PASS] test_gmsh_msh2_cad_roundtrip_hybrid_import (cells=" << loaded.cells.size()
              << ", tri=" << loaded.num_triangles << ", quad=" << loaded.num_quads
              << ", max_GCL=" << max_gcl << ")\n";
}

void test_3d_hybrid_wedge_hex_rhie_chow_simple_cavity() {
    using namespace anupravaha;
    ThreadPool pool(4);
    HybridMesh3D m3 = HybridMesh3D::build_hybrid_box_3d(10, 10, 10, 1.0, 1.0, 1.0, 0.03);
    Cavity3DResult res = solve_3d_cavity_simple(m3, 100.0, 140, pool,
                                                "results/cavity_3d_re100_wedge_hex.vtk");
    ASSERT_TRUE(res.num_wedges > 0 && res.num_hexes > 0,
                "3D Navier-Stokes mesh must contain mixed Wedges and Hexahedra");
    ASSERT_TRUE(res.u_upper_vortex > 0.15 && res.u_return_core < -0.05,
                "3D cubic lid-driven cavity must form primary 3D lid-driven vortex and negative return core");
    ASSERT_TRUE(res.max_mass_imbalance < 1e-5 && res.u_centerline_rmse_ku < 0.065,
                "3D Rhie-Chow SIMPLE must conserve 3D cell mass and match Ku, Hirsh & Taylor (1987) centerline profile");
    std::cout << "[PASS] test_3d_hybrid_wedge_hex_rhie_chow_simple_cavity (3D_cells="
              << res.num_cells << ", u_upper=" << res.u_upper_vortex
              << ", u_return=" << res.u_return_core
              << ", Ku1987_RMSE=" << res.u_centerline_rmse_ku
              << ", max_div=" << res.max_mass_imbalance << ")\n";
}

void test_ilu0_gmres_high_peclet_unstructured_acceleration() {
    using namespace anupravaha;
    ThreadPool pool(4);
    HybridMesh mesh = HybridMesh::build_hybrid_box(28, 28, 1.0, 1.0, 0.10);
    const int nc = static_cast<int>(mesh.cells.size());
    CSRBuilder bld(nc);
    std::vector<double> rhs(static_cast<size_t>(nc), 0.0);
    const Vec2 vel{5.5, -3.8};
    const double gamma = 0.035;

    for (const auto& f : mesh.faces) {
        double mf = dot(vel, f.area_vec);
        double df = gamma * f.E_mag / std::max(f.dist_PN, 1e-12);
        if (!f.is_boundary) {
            int P = f.owner, N = f.neighbor;
            double fp = std::max(mf, 0.0), fn = std::max(-mf, 0.0);
            bld.add(P, P, df + fp);
            bld.add(P, N, -(df + fn));
            bld.add(N, N, df + fn);
            bld.add(N, P, -(df + fp));
        } else {
            int P = f.owner;
            bld.add(P, P, df + std::max(mf, 0.0));
            double tb = (f.bc_tag == BCTag::Left || f.bc_tag == BCTag::Top) ? 1.0 : 0.0;
            rhs[static_cast<size_t>(P)] += (df + std::max(-mf, 0.0)) * tb;
        }
    }
    CSRMatrix A = bld.finalize();
    CSR_ILU0 ilu0(A);

    std::vector<double> x_jac(static_cast<size_t>(nc), 0.0);
    std::vector<double> x_ilu(static_cast<size_t>(nc), 0.0);
    GMRESStats st_jac = solve_gmres(A, rhs, x_jac, 25, 1e-10, 400, nullptr, pool);
    GMRESStats st_ilu = solve_gmres(A, rhs, x_ilu, 25, 1e-10, 400, &ilu0, pool);

    ASSERT_TRUE(st_jac.converged && st_ilu.converged, "Both Jacobi-GMRES and ILU0-GMRES must converge");
    ASSERT_TRUE(st_ilu.iterations * 2 < st_jac.iterations,
                "ILU(0)-GMRES(25) must reduce unstructured high-Peclet iterations by >2x over Jacobi-GMRES");
    double max_diff = 0.0;
    for (int i = 0; i < nc; ++i) {
        max_diff = std::max(max_diff, std::fabs(x_jac[static_cast<size_t>(i)] - x_ilu[static_cast<size_t>(i)]));
    }
    ASSERT_TRUE(max_diff < 1e-8, "ILU(0)-GMRES must converge to identical high-Peclet field");
    std::cout << "[PASS] test_ilu0_gmres_high_peclet_unstructured_acceleration (cells=" << nc
              << ", Jacobi_GMRES=" << st_jac.iterations << " -> ILU0_GMRES=" << st_ilu.iterations
              << ", speedup=" << static_cast<double>(st_jac.iterations) / st_ilu.iterations << "x)\n";
}

void test_unsteady_piso_taylor_green_vortex_decay() {
    using namespace anupravaha;
    ThreadPool pool(4);
    HybridMesh mesh = HybridMesh::build_hybrid_box(24, 24, 1.0, 1.0, 0.06);
    UnsteadyPISOResult res = solve_unsteady_piso_taylor_green(
        mesh, 0.02, 0.005, 40, pool, "results/piso_taylor_green_unsteady.vtk");
    ASSERT_TRUE(res.ke_rel_error < 0.035 && res.velocity_l2_error < 0.035,
                "2-stage Unsteady PISO must match analytical Taylor-Green viscous kinetic-energy decay");
    ASSERT_TRUE(res.max_mass_divergence < 1e-11,
                "2-stage Unsteady PISO must enforce discrete divergence-free fluxes at every time step");
    std::cout << "[PASS] test_unsteady_piso_taylor_green_vortex_decay (steps=" << res.num_steps
              << ", KE_sim=" << res.ke_final_sim << ", KE_exact=" << res.ke_final_exact
              << ", KE_rel_err=" << res.ke_rel_error << ", max_div=" << res.max_mass_divergence << ")\n";
}

void test_conjugate_heat_transfer_harmonic_interface_fvm() {
    using namespace anupravaha;
    ThreadPool pool(4);
    HybridMesh mesh = HybridMesh::build_hybrid_box(24, 24, 1.0, 1.0, 0.0);
    // 1. Stagnant 2-layer composite slab (k_solid = 10, k_fluid = 1): exact T_int = 390.90909 K
    CHTResult st_cond = solve_conjugate_heat_transfer_fvm(mesh, 10.0, 1.0, 0.0, pool, "");
    ASSERT_NEAR(st_cond.interface_temp_mean, st_cond.interface_temp_exact_1d, 0.35,
                "Harmonic CHT interface conductance must reproduce exact composite-slab interface temperature");
    ASSERT_TRUE(st_cond.flux_conservation_rel_err < 1e-8,
                "Monolithic CHT must conserve heat flux across the solid-fluid interface");

    // 2. Flowing coolant channel (u_max = 1.5): convective heat extraction lowers interface T and raises Q
    CHTResult st_flow = solve_conjugate_heat_transfer_fvm(
        mesh, 10.0, 1.0, 1.5, pool, "results/cht_solid_fluid_coupled.vtk");
    ASSERT_TRUE(st_flow.q_interface_s2f > st_cond.q_interface_s2f * 1.25 &&
                    st_flow.interface_temp_mean < st_cond.interface_temp_mean - 1.5,
                "Coolant advection must increase solid-to-fluid heat extraction and cool the solid interface");
    ASSERT_TRUE(st_flow.flux_conservation_rel_err < 1e-7,
                "Flowing CHT must strictly conserve global thermal energy (Q_hot = Q_interface = Q_cold + Q_outflow)");
    std::cout << "[PASS] test_conjugate_heat_transfer_harmonic_interface_fvm (T_int_cond="
              << st_cond.interface_temp_mean << " vs exact=" << st_cond.interface_temp_exact_1d
              << ", Q_cond=" << st_cond.q_interface_s2f << " -> Q_flow=" << st_flow.q_interface_s2f
              << ", flux_err=" << st_flow.flux_conservation_rel_err << ")\n";
}

void test_3d_gmsh_msh2_wedge_hex_cad_roundtrip() {
    using namespace anupravaha;
    ThreadPool pool(4);
    HybridMesh3D orig = HybridMesh3D::build_hybrid_box_3d(6, 6, 6, 1.0, 1.0, 1.0, 0.08);
    std::string path3d = "results/sample_hybrid_3d_cad.msh";
    export_gmsh_3d_msh2(orig, path3d);
    HybridMesh3D loaded = import_gmsh_3d_msh2(path3d);

    ASSERT_TRUE(loaded.cells.size() == orig.cells.size() &&
                    loaded.num_wedges == orig.num_wedges && loaded.num_hexes == orig.num_hexes,
                "3D Gmsh .msh CAD importer must preserve exact 3D Wedge and Hexahedron counts");
    ASSERT_NEAR(loaded.total_volume(), orig.total_volume(), 1e-11,
                "3D Gmsh .msh CAD importer must preserve total 3D polyhedral volume");
    double gcl3 = loaded.max_gcl_residual();
    double wlsq3 = loaded.verify_linear_wlsq_exactness(pool);
    ASSERT_TRUE(gcl3 < 1e-14 && wlsq3 < 1e-13,
                "Imported 3D Gmsh Wedge+Hex mesh must satisfy 3D GCL and 3D WLSQ linear exactness");
    std::cout << "[PASS] test_3d_gmsh_msh2_wedge_hex_cad_roundtrip (3D_cells=" << loaded.cells.size()
              << ", wedges=" << loaded.num_wedges << ", hexes=" << loaded.num_hexes
              << ", max_GCL3D=" << gcl3 << ", WLSQ3D_err=" << wlsq3 << ")\n";
}

void test_clsvof_young_laplace_capillary_pressure_jump() {
    using namespace anupravaha;
    ThreadPool pool(4);
    HybridMesh mesh = HybridMesh::build_hybrid_box(36, 36, 1.0, 1.0, 0.04);
    CLSVOFDropletResult res = solve_clsvof_young_laplace(
        mesh, 0.25, 0.50, pool, "results/clsvof_young_laplace_droplet.vtk");
    ASSERT_TRUE(res.laplace_rel_error < 0.045,
                "Balanced-force CLSVOF CSF solver must reproduce Young-Laplace delta_p = sigma/R within 4.5%");
    ASSERT_TRUE(res.vof_mass_rel_drift < 1e-12,
                "Conservative CLSVOF flux update must conserve droplet VOF mass to machine precision");
    std::cout << "[PASS] test_clsvof_young_laplace_capillary_pressure_jump (dp_sim=" << res.delta_p_sim
              << " vs exact=" << res.delta_p_exact << ", rel_err=" << res.laplace_rel_error
              << ", mass_drift=" << res.vof_mass_rel_drift << ")\n";
}

void test_ibm_micro_auv_myring_hull_drag_reduction() {
    using namespace anupravaha;
    ThreadPool pool(4);
    HybridMesh mesh = HybridMesh::build_hybrid_box(40, 20, 2.0, 1.0, 0.02);
    IBMAUVResult res = solve_ibm_micro_auv_hull_comparison(
        mesh, 100.0, pool, "results/ibm_micro_auv_myring_hull.vtk");
    ASSERT_TRUE(res.cd_bluff_cylinder > 0.8 && res.cd_myring_auv_hull > 0.2,
                "IBM Brinkman drag coefficients must lie in physical viscous regime");
    ASSERT_TRUE(res.drag_reduction_pct > 20.0,
                "Streamlined Myring Micro-AUV hull must reduce hydrodynamic drag by >20% vs bluff cylinder");
    std::cout << "[PASS] test_ibm_micro_auv_myring_hull_drag_reduction (Cd_bluff="
              << res.cd_bluff_cylinder << " -> Cd_Myring_AUV=" << res.cd_myring_auv_hull
              << ", drag_drop=" << res.drag_reduction_pct << "%)\n";
}

void test_chebyshev_polynomial_amg_sync_free_acceleration() {
    using namespace anupravaha;
    ThreadPool pool(4);
    HybridMesh mesh = HybridMesh::build_hybrid_box(40, 40, 1.0, 1.0, 0.12);
    ChebyshevAMGStats st = benchmark_chebyshev_polynomial_amg(mesh, 4, pool);
    ASSERT_TRUE(st.chebyshev_amg_iters < st.standard_amg_iters &&
                    st.speedup_over_jacobi > 9.0 && st.max_solution_diff < 1e-8,
                "Degree-4 Chebyshev-AMG must beat standard damped-Jacobi AMG and achieve >9x speedup over Jacobi-PCG");
    std::cout << "[PASS] test_chebyshev_polynomial_amg_sync_free_acceleration (Jacobi="
              << st.jacobi_pcg_iters << " -> Std_AMG=" << st.standard_amg_iters
              << " -> Cheb4_AMG=" << st.chebyshev_amg_iters
              << ", speedup=" << st.speedup_over_jacobi << "x)\n";
}

void test_cpp20_spectral_fno2d_operator_surrogate() {
    using namespace anupravaha;
    ThreadPool pool(4);
    CppFNO2DStats st = benchmark_cpp20_spectral_fno2d(16, 4, pool);
    ASSERT_TRUE(st.mean_rel_l2_error < 0.02 && st.inference_speedup > 15.0,
                "Pure C++20 Spectral FNO-2D surrogate must predict unseen FVM fields to <2% error at >15x speedup");
    std::cout << "[PASS] test_cpp20_spectral_fno2d_operator_surrogate (rel_L2_err="
              << st.mean_rel_l2_error << ", speedup=" << st.inference_speedup << "x)\n";
}

void test_closed_loop_adjoint_thermal_topology_optimization() {
    using namespace anupravaha;
    ThreadPool pool(4);
    HybridMesh mesh = HybridMesh::build_hybrid_box(18, 18, 1.0, 1.0, 0.05);
    AdjointTopOptResult res = solve_adjoint_thermal_topology_optimization(
        mesh, 0.40, 18, pool, "results/adjoint_topology_optimized_fin.vtk");
    ASSERT_NEAR(res.volume_fraction_final, 0.40, 1e-6,
                "Adjoint SIMP optimality-criteria bisection must enforce exact 40% conductive material budget");
    ASSERT_TRUE(res.compliance_reduction_pct > 35.0,
                "Closed-loop Discrete-Adjoint topology optimizer must cut thermal compliance by >35%");
    std::cout << "[PASS] test_closed_loop_adjoint_thermal_topology_optimization (J_init="
              << res.initial_compliance_J << " -> J_final=" << res.final_compliance_J
              << ", drop=" << res.compliance_reduction_pct << "%, vol=" << res.volume_fraction_final << ")\n";
}

void test_kelly_conforming_hybrid_amr_error_reduction() {
    using namespace anupravaha;
    ThreadPool pool(4);
    AMRBenchmarkResult res = solve_kelly_conforming_amr_poisson(
        10, 0.25, pool, "results/amr_kelly_refined_hybrid.vtk");
    ASSERT_TRUE(res.max_gcl_amr < 1e-14 && res.amr_cells < res.uniform_fine_cells,
                "Conforming Red-Green Hybrid AMR must maintain exact GCL with zero hanging nodes");
    ASSERT_TRUE(res.error_reduction_factor > 2.2,
                "Kelly-guided Hybrid AMR must cut localized sharp-gradient L2 error by >2.2x");
    std::cout << "[PASS] test_kelly_conforming_hybrid_amr_error_reduction (coarse="
              << res.coarse_cells << " -> AMR=" << res.amr_cells
              << " vs uniform=" << res.uniform_fine_cells
              << ", err_drop=" << res.error_reduction_factor << "x, GCL=" << res.max_gcl_amr << ")\n";
}

void test_p1_radiative_convective_participating_media_fvm() {
    using namespace anupravaha;
    ThreadPool pool(4);
    HybridMesh mesh = HybridMesh::build_hybrid_box(20, 20, 1.0, 1.0, 0.04);
    P1RadiationResult res = solve_p1_radiative_convective_fvm(
        mesh, 2.0, 0.85, pool, "results/p1_radiation_participating_media.vtk");
    ASSERT_TRUE(res.radiative_enhancement_ratio > 1.35,
                "Coupled P1 participating-media radiation must boost total wall Nusselt heat transfer by >35%");
    ASSERT_TRUE(res.global_heat_balance_rel_err < 1e-8,
                "Coupled P1 conductive + radiative wall fluxes must satisfy global energy conservation");
    std::cout << "[PASS] test_p1_radiative_convective_participating_media_fvm (Nu_cond="
              << res.nu_pure_conduction << " -> Nu_P1_total=" << res.nu_total_p1_radiation
              << ", ratio=" << res.radiative_enhancement_ratio
              << "x, balance_err=" << res.global_heat_balance_rel_err << ")\n";
}

void test_mhd_hartmann_liquid_metal_lorentz_channel() {
    using namespace anupravaha;
    ThreadPool pool(4);
    MHDHartmannResult ha0 = solve_mhd_hartmann_channel_fvm(48, 0.0, pool);
    MHDHartmannResult ha8 = solve_mhd_hartmann_channel_fvm(48, 8.0, pool);
    ASSERT_TRUE(ha0.profile_rel_l2_error < 0.01 && ha8.profile_rel_l2_error < 0.015,
                "Unstructured MHD Lorentz-force FVM must match analytical Hartmann hyperbolic profile within 1.5%");
    ASSERT_TRUE(ha8.centerline_ratio_sim < ha0.centerline_ratio_sim,
                "Transverse Hartmann magnetic damping must flatten the core velocity profile (u_max/u_bar drops)");
    std::cout << "[PASS] test_mhd_hartmann_liquid_metal_lorentz_channel (Ha=0 err="
              << ha0.profile_rel_l2_error << ", Ha=8 err=" << ha8.profile_rel_l2_error
              << ", u_max/u_mean: " << ha0.centerline_ratio_sim << " -> " << ha8.centerline_ratio_sim << ")\n";
}

void test_modal_dg_p2_ssprk3_third_order_accuracy() {
    using namespace anupravaha;
    DGP2ConvergenceResult res = benchmark_modal_dg_p2_ssprk3(16, 32);
    ASSERT_TRUE(res.observed_order_p2 > 2.80 && res.accuracy_gain_over_fvm1 > 40.0,
                "Modal Legendre P^2 SSP-RK3 Discontinuous Galerkin must achieve ~3rd-order accuracy and >40x gain over FVM1");
    std::cout << "[PASS] test_modal_dg_p2_ssprk3_third_order_accuracy (order_P2="
              << res.observed_order_p2 << ", err_fine=" << res.err_fine_p2
              << ", gain_vs_FVM1=" << res.accuracy_gain_over_fvm1 << "x)\n";
}

void test_mixed_precision_fp32_preconditioned_fp64_krylov() {
    using namespace anupravaha;
    ThreadPool pool(4);
    HybridMesh mesh = HybridMesh::build_hybrid_box(28, 28, 1.0, 1.0, 0.10);
    MixedPrecisionStats st = benchmark_mixed_precision_fp32_fp64_solver(mesh, pool);
    ASSERT_TRUE(st.final_fp64_residual < 1e-11 && st.parity_diff_vs_fp64 < 1e-10 &&
                    st.memory_saving_pct > 45.0,
                "FP32-preconditioned FP64 Krylov must reach full FP64 accuracy while saving 50% preconditioner memory");
    std::cout << "[PASS] test_mixed_precision_fp32_preconditioned_fp64_krylov (iters="
              << st.outer_fp64_iters << ", FP64_res=" << st.final_fp64_residual
              << ", parity_diff=" << st.parity_diff_vs_fp64
              << ", mem_saved=" << st.memory_saving_pct << "%)\n";
}

}  // namespace

int main() {
    test_hybrid_box_gcl_and_non_orthogonality();
    test_square_cylinder_enclosure_topology_and_vtk();
    test_parallel_pool_and_subdomain_halo_exchange();
    test_parallel_csr_pcg_and_bicgstab();
    test_wlsq_gradient_linear_exactness_on_skewed_hybrid_mesh();
    test_mms_second_order_convergence_on_skewed_hybrid_mesh();
    test_lid_driven_cavity_ghia_re100();
    test_natural_convection_heated_square_cylinder_de_dalal();
    test_leaky_dielectric_ehd_taylor_regimes();
    test_hybrid_battery_pcm_enthalpy_porosity_cooling();
    test_rcm_bandwidth_compression_on_hybrid_unstructured_mesh();
    test_dual_autodiff_differentiable_unstructured_fvm_sensitivity();
    test_venkatakrishnan_muscl_compressible_sod_shock_tube();
    test_3d_hybrid_wedge_hex_gcl_wlsq_and_mms();
    test_unstructured_amg_pcg_iteration_reduction();
    test_discrete_adjoint_matches_dual_autodiff_to_machine_precision();
    test_arm64_neon_simd_ellpack_spmv_parity();
    test_gmsh_msh2_cad_roundtrip_hybrid_import();
    test_3d_hybrid_wedge_hex_rhie_chow_simple_cavity();
    test_ilu0_gmres_high_peclet_unstructured_acceleration();
    test_unsteady_piso_taylor_green_vortex_decay();
    test_conjugate_heat_transfer_harmonic_interface_fvm();
    test_3d_gmsh_msh2_wedge_hex_cad_roundtrip();
    test_clsvof_young_laplace_capillary_pressure_jump();
    test_ibm_micro_auv_myring_hull_drag_reduction();
    test_chebyshev_polynomial_amg_sync_free_acceleration();
    test_cpp20_spectral_fno2d_operator_surrogate();
    test_closed_loop_adjoint_thermal_topology_optimization();
    test_kelly_conforming_hybrid_amr_error_reduction();
    test_p1_radiative_convective_participating_media_fvm();
    test_mhd_hartmann_liquid_metal_lorentz_channel();
    test_modal_dg_p2_ssprk3_third_order_accuracy();
    test_mixed_precision_fp32_preconditioned_fp64_krylov();
    std::cout << "All Cycle-1..13 (33/33) 2D+3D+Gmsh3D+3D-SIMPLE+ILU0-GMRES+PISO+CHT+CLSVOF+IBM-AUV+ChebAMG+FNO2D+TopOpt+AMR+P1Rad+MHD+DGP2+FP32/FP64 C++20 TDD tests passed!\n";
    return 0;
}
