#include "anupravaha/c_api.h"

#include <algorithm>
#include <cmath>

#include "anupravaha/amg_adjoint.hpp"
#include "anupravaha/amr_dg_mhd_rad.hpp"
#include "anupravaha/clsvof_ibm_fno.hpp"
#include "anupravaha/gmsh_io_3d_flow.hpp"
#include "anupravaha/gradient.hpp"
#include "anupravaha/krylov_piso_cht.hpp"
#include "anupravaha/mesh.hpp"
#include "anupravaha/mesh3d.hpp"
#include "anupravaha/mit_frontier.hpp"
#include "anupravaha/parallel.hpp"

#include <fstream>
#include <iomanip>

extern "C" {

AnuMesh2DStats anu_analyze_hybrid_2d(int nx, int ny, double skew_amp, int num_threads) {
    using namespace anupravaha;
    ThreadPool pool(std::max(1, num_threads));
    HybridMesh mesh = HybridMesh::build_hybrid_box(nx, ny, 1.0, 1.0, skew_amp);
    RCMResult rcm = compute_rcm_reordering(mesh);
    WLSQGradient wlsq(mesh);

    const int nc = static_cast<int>(mesh.cells.size());
    std::vector<double> phi(static_cast<size_t>(nc), 0.0);
    std::vector<Vec2> grad(static_cast<size_t>(nc));
    for (int i = 0; i < nc; ++i) {
        const auto& c = mesh.cells[static_cast<size_t>(i)].centroid;
        phi[static_cast<size_t>(i)] = 1.5 - 2.2 * c.x + 3.7 * c.y;
    }
    wlsq.compute(phi, grad, pool);
    double max_gerr = 0.0;
    for (int i = 0; i < nc; ++i) {
        double err = std::hypot(grad[static_cast<size_t>(i)].x - (-2.2),
                                grad[static_cast<size_t>(i)].y - 3.7);
        max_gerr = std::max(max_gerr, err);
    }

    double max_gcl = 0.0;
    for (const auto& cell : mesh.cells) {
        Vec2 s{0.0, 0.0};
        for (size_t k = 0; k < cell.faces.size(); ++k) {
            s += mesh.faces[static_cast<size_t>(cell.faces[k])].area_vec * cell.face_signs[k];
        }
        max_gcl = std::max(max_gcl, norm(s));
    }

    AnuMesh2DStats st{};
    st.num_cells = nc;
    st.num_faces = static_cast<int>(mesh.faces.size());
    st.original_bandwidth = rcm.original_bandwidth;
    st.rcm_bandwidth = rcm.rcm_bandwidth;
    st.compression_ratio = rcm.compression_ratio;
    st.max_gcl_residual = max_gcl;
    st.linear_wlsq_error = max_gerr;
    return st;
}

AnuMesh3DStats anu_solve_hybrid_3d_mms(int n_sub, double skew_amp, int num_threads) {
    using namespace anupravaha;
    ThreadPool pool(std::max(1, num_threads));
    HybridMesh3D m3 = HybridMesh3D::build_hybrid_box_3d(n_sub, n_sub, n_sub, 1.0, 1.0, 1.0, skew_amp);
    MMS3DResult mms = solve_3d_hybrid_mms(n_sub, skew_amp, pool);

    AnuMesh3DStats st{};
    st.num_cells = m3.num_wedges + m3.num_hexes;
    st.num_wedges = m3.num_wedges;
    st.num_hexes = m3.num_hexes;
    st.max_gcl3d_residual = m3.max_gcl_residual();
    st.linear_wlsq3d_error = m3.verify_linear_wlsq_exactness(pool);
    st.mms_l2_error = mms.l2_error;
    return st;
}

int anu_discrete_adjoint_sensitivities(int nx, int ny, double skew_amp, double gamma_val,
                                       double* out_objective, double* out_total_dJ_dgamma,
                                       double* out_temperature, double* out_sensitivities,
                                       int max_buffer_len) {
    using namespace anupravaha;
    ThreadPool pool(4);
    HybridMesh mesh = HybridMesh::build_hybrid_box(nx, ny, 1.0, 1.0, skew_amp);
    const int nc = static_cast<int>(mesh.cells.size());
    if (nc > max_buffer_len) return -nc;

    DiscreteAdjointResult res = solve_unstructured_discrete_adjoint(mesh, gamma_val, pool);
    if (out_objective) *out_objective = res.objective_J;
    if (out_total_dJ_dgamma) *out_total_dJ_dgamma = res.dJ_dgamma_global;
    for (int i = 0; i < nc; ++i) {
        if (out_temperature) out_temperature[i] = res.temperature[static_cast<size_t>(i)];
        if (out_sensitivities) out_sensitivities[i] = res.cell_sensitivities[static_cast<size_t>(i)];
    }
    return nc;
}

AnuV6FrontierStats anu_run_v6_frontier_benchmarks(int write_csvs, int num_threads) {
    using namespace anupravaha;
    ThreadPool pool(std::max(1, num_threads));

    // 1. ILU(0)-GMRES(25) vs Jacobi-GMRES(25) on skewed high-Peclet unstructured mesh
    HybridMesh m_pe = HybridMesh::build_hybrid_box(28, 28, 1.0, 1.0, 0.10);
    const int nc_pe = static_cast<int>(m_pe.cells.size());
    CSRBuilder bld(nc_pe);
    std::vector<double> rhs(static_cast<size_t>(nc_pe), 0.0);
    const Vec2 vel{5.5, -3.8};
    const double gamma = 0.035;
    for (const auto& f : m_pe.faces) {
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
    CSRMatrix A_pe = bld.finalize();
    CSR_ILU0 ilu0(A_pe);
    std::vector<double> x_jac(static_cast<size_t>(nc_pe), 0.0);
    std::vector<double> x_ilu(static_cast<size_t>(nc_pe), 0.0);
    GMRESStats st_jac = solve_gmres(A_pe, rhs, x_jac, 25, 1e-10, 400, nullptr, pool);
    GMRESStats st_ilu = solve_gmres(A_pe, rhs, x_ilu, 25, 1e-10, 400, &ilu0, pool);

    // 2. Unsteady 2-Stage PISO Taylor-Green Vortex
    HybridMesh m_tg = HybridMesh::build_hybrid_box(24, 24, 1.0, 1.0, 0.06);
    UnsteadyPISOResult piso = solve_unsteady_piso_taylor_green(m_tg, 0.02, 0.005, 40, pool, "");

    // 3. Monolithic Harmonic CHT
    HybridMesh m_cht = HybridMesh::build_hybrid_box(24, 24, 1.0, 1.0, 0.0);
    CHTResult cht = solve_conjugate_heat_transfer_fvm(m_cht, 10.0, 1.0, 1.5, pool, "");

    // 4. 3D Wedge+Hexahedron Rhie-Chow SIMPLE Cubic Cavity (Re = 100)
    HybridMesh3D m3 = HybridMesh3D::build_hybrid_box_3d(10, 10, 10, 1.0, 1.0, 1.0, 0.03);
    Cavity3DResult c3d = solve_3d_cavity_simple(m3, 100.0, 140, pool, "");

    if (write_csvs != 0) {
        std::ofstream fg("results/v6_gmres_history.csv");
        fg << "iter,jacobi_gmres_res,ilu0_gmres_res\n" << std::setprecision(10);
        size_t nmax = std::max(st_jac.residual_history.size(), st_ilu.residual_history.size());
        for (size_t k = 0; k < nmax; ++k) {
            double rj = (k < st_jac.residual_history.size()) ? st_jac.residual_history[k]
                                                             : st_jac.residual_history.back();
            double ri = (k < st_ilu.residual_history.size()) ? st_ilu.residual_history[k]
                                                             : st_ilu.residual_history.back();
            fg << k << "," << rj << "," << ri << "\n";
        }

        std::ofstream fp("results/v6_piso_history.csv");
        fp << "step,time_s,ke_sim,ke_exact\n" << std::setprecision(10);
        for (size_t k = 0; k < piso.time_history.size(); ++k) {
            fp << k << "," << piso.time_history[k] << "," << piso.ke_sim_history[k] << ","
               << piso.ke_exact_history[k] << "\n";
        }
    }

    AnuV6FrontierStats out{};
    out.gmres_jacobi_iters = st_jac.iterations;
    out.gmres_ilu0_iters = st_ilu.iterations;
    out.gmres_speedup = static_cast<double>(st_jac.iterations) / std::max(1, st_ilu.iterations);
    out.piso_ke_rel_error = piso.ke_rel_error;
    out.piso_max_div = piso.max_mass_divergence;
    out.cht_interface_temp_K = cht.interface_temp_mean;
    out.cht_flux_rel_err = cht.flux_conservation_rel_err;
    out.cavity3d_ku_rmse = c3d.u_centerline_rmse_ku;
    return out;
}

AnuV7MultiphysicsSciMLStats anu_run_v7_multiphysics_sciml_benchmarks(int write_csvs,
                                                                     int num_threads) {
    using namespace anupravaha;
    ThreadPool pool(std::max(1, num_threads));

    HybridMesh m_cls = HybridMesh::build_hybrid_box(36, 36, 1.0, 1.0, 0.04);
    CLSVOFDropletResult cls = solve_clsvof_young_laplace(m_cls, 0.25, 0.50, pool, "");

    HybridMesh m_ibm = HybridMesh::build_hybrid_box(40, 20, 2.0, 1.0, 0.02);
    IBMAUVResult ibm = solve_ibm_micro_auv_hull_comparison(m_ibm, 100.0, pool, "");

    HybridMesh m_amg = HybridMesh::build_hybrid_box(40, 40, 1.0, 1.0, 0.12);
    ChebyshevAMGStats cheb = benchmark_chebyshev_polynomial_amg(m_amg, 4, pool);

    CppFNO2DStats fno = benchmark_cpp20_spectral_fno2d(16, 4, pool);

    HybridMesh m_top = HybridMesh::build_hybrid_box(18, 18, 1.0, 1.0, 0.05);
    AdjointTopOptResult top =
        solve_adjoint_thermal_topology_optimization(m_top, 0.40, 18, pool, "");

    if (write_csvs != 0) {
        std::ofstream fc("results/v7_clsvof_radii.csv");
        fc << "radius_m,dp_sim_Pa,dp_exact_Pa,rel_error\n" << std::setprecision(10);
        for (double r : {0.16, 0.20, 0.25, 0.30, 0.35}) {
            auto cr = solve_clsvof_young_laplace(m_cls, r, 0.50, pool, "");
            fc << r << "," << cr.delta_p_sim << "," << cr.delta_p_exact << ","
               << cr.laplace_rel_error << "\n";
        }

        std::ofstream ft("results/v7_topopt_history.csv");
        ft << "iter,compliance_J,normalized_J\n" << std::setprecision(10);
        double j0 = std::max(top.initial_compliance_J, 1e-30);
        for (size_t k = 0; k < top.compliance_history.size(); ++k) {
            ft << k << "," << top.compliance_history[k] << ","
               << (top.compliance_history[k] / j0) << "\n";
        }
    }

    AnuV7MultiphysicsSciMLStats st{};
    st.clsvof_laplace_rel_err = cls.laplace_rel_error;
    st.clsvof_mass_drift = cls.vof_mass_rel_drift;
    st.ibm_cd_bluff = ibm.cd_bluff_cylinder;
    st.ibm_cd_myring_auv = ibm.cd_myring_auv_hull;
    st.ibm_drag_reduction_pct = ibm.drag_reduction_pct;
    st.cheb_amg_iters = cheb.chebyshev_amg_iters;
    st.cheb_amg_speedup = cheb.speedup_over_jacobi;
    st.fno2d_rel_l2_err = fno.mean_rel_l2_error;
    st.fno2d_speedup = fno.inference_speedup;
    st.topopt_compliance_drop_pct = top.compliance_reduction_pct;
    return st;
}

AnuV8ExascaleStats anu_run_v8_exascale_benchmarks(int write_csvs, int num_threads) {
    using namespace anupravaha;
    ThreadPool pool(std::max(1, num_threads));

    AMRBenchmarkResult amr = solve_kelly_conforming_amr_poisson(10, 0.25, pool, "");
    HybridMesh m_p1 = HybridMesh::build_hybrid_box(20, 20, 1.0, 1.0, 0.04);
    P1RadiationResult p1 = solve_p1_radiative_convective_fvm(m_p1, 2.0, 0.85, pool, "");

    MHDHartmannResult ha0 = solve_mhd_hartmann_channel_fvm(48, 0.0, pool);
    MHDHartmannResult ha4 = solve_mhd_hartmann_channel_fvm(48, 4.0, pool);
    MHDHartmannResult ha8 = solve_mhd_hartmann_channel_fvm(48, 8.0, pool);

    DGP2ConvergenceResult dg = benchmark_modal_dg_p2_ssprk3(16, 32);

    HybridMesh m_mix = HybridMesh::build_hybrid_box(28, 28, 1.0, 1.0, 0.10);
    MixedPrecisionStats mix = benchmark_mixed_precision_fp32_fp64_solver(m_mix, pool);

    if (write_csvs != 0) {
        std::ofstream fm("results/v8_mhd_hartmann_profiles.csv");
        fm << "y,u_ha0_sim,u_ha0_ex,u_ha4_sim,u_ha4_ex,u_ha8_sim,u_ha8_ex\n"
           << std::setprecision(10);
        size_t ns = std::min({ha0.y_coords.size(), ha4.y_coords.size(), ha8.y_coords.size()});
        for (size_t k = 0; k < ns; ++k) {
            fm << ha0.y_coords[k] << "," << ha0.u_norm_sim[k] << "," << ha0.u_norm_exact[k] << ","
               << ha4.u_norm_sim[k] << "," << ha4.u_norm_exact[k] << "," << ha8.u_norm_sim[k] << ","
               << ha8.u_norm_exact[k] << "\n";
        }

        std::ofstream fd("results/v8_dg_p2_convergence.csv");
        fd << "cells_N,dg_p2_l2_err,fvm1_l2_err\n" << std::setprecision(10);
        for (int n_c : {8, 16, 32, 64}) {
            auto d_sub = benchmark_modal_dg_p2_ssprk3(n_c, 2 * n_c);
            auto d_f1 = benchmark_modal_dg_p2_ssprk3(std::max(4, n_c / 2), n_c);
            fd << n_c << "," << d_sub.err_coarse_p2 << "," << d_f1.err_fine_fvm1 << "\n";
        }
    }

    AnuV8ExascaleStats out{};
    out.amr_cells = amr.amr_cells;
    out.amr_uniform_fine_cells = amr.uniform_fine_cells;
    out.amr_error_drop_factor = amr.error_reduction_factor;
    out.p1_rad_enhancement_ratio = p1.radiative_enhancement_ratio;
    out.p1_rad_balance_err = p1.global_heat_balance_rel_err;
    out.mhd_ha8_rel_l2_err = ha8.profile_rel_l2_error;
    out.dg_p2_order = dg.observed_order_p2;
    out.dg_p2_gain_over_fvm1 = dg.accuracy_gain_over_fvm1;
    out.mixed_fp32_fp64_parity = mix.parity_diff_vs_fp64;
    return out;
}

}  // extern "C"
