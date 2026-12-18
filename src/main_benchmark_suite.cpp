#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include "anupravaha/fvm_scalar.hpp"
#include "anupravaha/gradient.hpp"
#include "anupravaha/linalg.hpp"
#include "anupravaha/mesh.hpp"
#include "anupravaha/mit_frontier.hpp"
#include "anupravaha/multiphysics.hpp"
#include "anupravaha/navier_stokes.hpp"
#include "anupravaha/parallel.hpp"

int main(int argc, char** argv) {
    using namespace anupravaha;
    constexpr double kPi = 3.14159265358979323846;
    bool scaling_only = (argc > 1 && std::string(argv[1]) == "--scaling-only");

    std::cout << "=====================================================================\n"
              << "  AnuPravaha-X: C++17 Parallel Hybrid-Unstructured Multiphysics FVM  \n"
              << "=====================================================================\n";

    ThreadPool pool(4);

    if (!scaling_only) {

    // -------------------------------------------------------------------------
    // 1. Method of Manufactured Solutions (MMS) Order-of-Accuracy Study
    // -------------------------------------------------------------------------
    std::cout << "\n[1/5] Running Skewed Hybrid-Mesh (Tri+Quad) MMS Convergence Study...\n";
    std::vector<int> mms_grids = {12, 24, 48, 96};
    auto mms_corr = run_mms_convergence_study(mms_grids, 0.14, true, pool);
    auto mms_uncorr = run_mms_convergence_study(mms_grids, 0.14, false, pool);

    {
        std::ofstream ofs("results/mms_convergence.csv");
        ofs << "scheme,n_base,num_cells,num_tri,num_quad,h,l2_error,linf_error,order_l2,"
               "order_linf,krylov_iters\n";
        ofs << std::setprecision(10);
        auto dump = [&](const std::string& name, const std::vector<MMSLevelResult>& vec) {
            for (const auto& r : vec) {
                ofs << name << "," << r.n_base << "," << r.num_cells << "," << r.num_tri
                    << "," << r.num_quad << "," << r.h << "," << r.l2_error << ","
                    << r.linf_error << "," << r.order_l2 << "," << r.order_linf << ","
                    << r.outer_iters << "\n";
            }
        };
        dump("NonOrtho_Corrected", mms_corr);
        dump("Uncorrected_Naive", mms_uncorr);
    }

    // Export 48x48 skewed hybrid MMS VTK field
    {
        HybridMesh m48 = HybridMesh::build_hybrid_box(48, 48, 1.0, 1.0, 0.14);
        Vec2 vel{1.2, -0.8};
        double gamma = 0.15;
        auto exact_fn = [](double x, double y) {
            return std::sin(kPi * x) * std::sin(kPi * y) +
                   0.25 * std::cos(kPi * x) * std::sin(kPi * y) + 0.5;
        };
        auto source_fn = [&](double x, double y) {
            double dx = kPi * std::cos(kPi * x) * std::sin(kPi * y) -
                        0.25 * kPi * std::sin(kPi * x) * std::sin(kPi * y);
            double dy = kPi * std::sin(kPi * x) * std::cos(kPi * y) +
                        0.25 * kPi * std::cos(kPi * x) * std::cos(kPi * y);
            double lap = -2.0 * kPi * kPi * (std::sin(kPi * x) * std::sin(kPi * y) +
                                             0.25 * std::cos(kPi * x) * std::sin(kPi * y));
            return vel.x * dx + vel.y * dy - gamma * lap;
        };
        auto phi_sim =
            solve_convection_diffusion_mms(m48, gamma, vel, exact_fn, source_fn, true, pool);
        std::vector<double> phi_ex(m48.cells.size()), err(m48.cells.size());
        for (size_t c = 0; c < m48.cells.size(); ++c) {
            phi_ex[c] = exact_fn(m48.cells[c].centroid.x, m48.cells[c].centroid.y);
            err[c] = std::fabs(phi_sim[c] - phi_ex[c]);
        }
        m48.write_vtk("results/mms_skewed_hybrid.vtk",
                      {{"phi_sim", phi_sim}, {"phi_exact", phi_ex}, {"abs_error", err}}, {});
    }
    std::cout << "      Fine-grid MMS order p_L2 = " << mms_corr.back().order_l2
              << " (E_corr = " << mms_corr.back().l2_error
              << " vs E_uncorr = " << mms_uncorr.back().l2_error << ")\n";

    // -------------------------------------------------------------------------
    // 2. Collocated Rhie-Chow SIMPLE Lid-Driven Cavity (Ghia et al. 1982)
    // -------------------------------------------------------------------------
    std::cout << "\n[2/5] Running Collocated Rhie-Chow SIMPLE Lid-Driven Cavity (Re=100, 400)...\n";
    {
        HybridMesh mcav = HybridMesh::build_hybrid_box(42, 42, 1.0, 1.0, 0.04);
        auto cav100 = solve_lid_driven_cavity(mcav, 100.0, 550, 1e-6, pool);
        auto cav400 = solve_lid_driven_cavity(mcav, 400.0, 750, 1e-6, pool);

        mcav.write_vtk("results/cavity_re100_hybrid.vtk",
                       {{"pressure", cav100.pressure}},
                       {{"velocity", cav100.velocity}});

        std::ofstream ufs("results/cavity_ghia_u_profile.csv");
        ufs << "coord,sim_re100,ghia_re100,sim_re400,ghia_re400\n" << std::setprecision(8);
        for (size_t k = 0; k < cav100.u_centerline.size(); ++k) {
            ufs << cav100.u_centerline[k].coord << "," << cav100.u_centerline[k].sim_val
                << "," << cav100.u_centerline[k].ghia_val << ","
                << cav400.u_centerline[k].sim_val << ","
                << cav400.u_centerline[k].ghia_val << "\n";
        }

        std::ofstream vfs("results/cavity_ghia_v_profile.csv");
        vfs << "coord,sim_re100,ghia_re100,sim_re400,ghia_re400\n" << std::setprecision(8);
        for (size_t k = 0; k < cav100.v_centerline.size(); ++k) {
            vfs << cav100.v_centerline[k].coord << "," << cav100.v_centerline[k].sim_val
                << "," << cav100.v_centerline[k].ghia_val << ","
                << cav400.v_centerline[k].sim_val << ","
                << cav400.v_centerline[k].ghia_val << "\n";
        }
        std::cout << "      Re=100 Ghia RMSE (u=" << cav100.ghia_u_rmse
                  << ", v=" << cav100.ghia_v_rmse << "); Re=400 RMSE (u="
                  << cav400.ghia_u_rmse << ", v=" << cav400.ghia_v_rmse << ")\n";
    }

    // -------------------------------------------------------------------------
    // 3. De & Dalal (2006) Natural Convection Around Heated Square Cylinder
    // -------------------------------------------------------------------------
    std::cout << "\n[3/5] Running De & Dalal (2006) Heated Square Cylinder Natural Convection...\n";
    {
        HybridMesh mcyl = HybridMesh::build_square_cylinder_enclosure(32, 0.25);
        std::ofstream nfs("results/de_dalal_natural_convection.csv");
        nfs << "rayleigh,prandtl,num_cells,num_tri,num_quad,nu_hot,q_hot,q_cold,"
               "energy_balance_rel_err,max_velocity,outer_iters\n"
            << std::setprecision(8);

        for (double ra : {1.0e3, 1.0e4, 1.0e5}) {
            int iters = (ra >= 1e5) ? 650 : 480;
            auto nc_res =
                solve_natural_convection_cylinder(mcyl, ra, 0.71, iters, 1e-5, pool);
            nfs << ra << "," << nc_res.prandtl << "," << mcyl.cells.size() << ","
                << mcyl.num_triangles << "," << mcyl.num_quads << "," << nc_res.nu_hot
                << "," << nc_res.q_hot << "," << nc_res.q_cold << ","
                << nc_res.energy_balance_rel_err << "," << nc_res.max_velocity << ","
                << nc_res.outer_iters << "\n";
            std::cout << "      Ra=" << ra << " -> Nu_cyl=" << nc_res.nu_hot
                      << ", balance_err=" << nc_res.energy_balance_rel_err << "\n";
            if (ra >= 1e5) {
                mcyl.write_vtk("results/de_dalal_ra1e5_hybrid.vtk",
                               {{"temperature", nc_res.temperature},
                                {"pressure", nc_res.pressure}},
                               {{"velocity", nc_res.velocity}});
            }
        }
    }

    // -------------------------------------------------------------------------
    // 4. Leaky-Dielectric Electrohydrodynamics (EHD - Taylor 1966) & Battery PCM
    // -------------------------------------------------------------------------
    std::cout << "\n[4/5] Running Leaky-Dielectric EHD (Taylor 1966) & Hybrid Battery-PCM Cooling...\n";
    {
        HybridMesh mehd = HybridMesh::build_hybrid_box(42, 42, 1.0, 1.0, 0.03);
        auto pro = solve_leaky_dielectric_ehd(mehd, 5.0, 2.0, 1.0, 0.20, pool);
        auto obl = solve_leaky_dielectric_ehd(mehd, 0.2, 2.0, 1.0, 0.20, pool);

        mehd.write_vtk("results/ehd_prolate_hybrid.vtk",
                       {{"alpha_vof", pro.alpha_vof},
                        {"electric_potential", pro.potential},
                        {"free_charge_density", pro.charge_density}},
                       {{"electric_field", pro.electric_field},
                        {"taylor_velocity", pro.velocity}});

        std::ofstream efs("results/ehd_taylor_summary.csv");
        efs << "regime,R_cond,S_perm,taylor_phi,core_ey_sim,core_ey_analytic,"
               "core_field_rel_err,pole_radial_vel,equator_radial_vel,max_charge_density\n"
            << std::setprecision(8);
        auto dump_ehd = [&](const std::string& label, const EHDResult& r) {
            efs << label << "," << r.R_cond << "," << r.S_perm << "," << r.taylor_phi
                << "," << r.core_ey_sim << "," << r.core_ey_analytic << ","
                << r.core_field_rel_err << "," << r.pole_radial_vel << ","
                << r.equator_radial_vel << "," << r.max_charge_density << "\n";
        };
        dump_ehd("Prolate_R5_S2", pro);
        dump_ehd("Oblate_R0p2_S2", obl);

        std::ofstream dfs("results/ehd_deformation_curves.csv");
        dfs << "regime,ca_e,d_taylor_exact,d_fvm_stress\n" << std::setprecision(8);
        for (const auto& pt : pro.deformation_curve) {
            dfs << "Prolate_R5_S2," << pt.ca_e << "," << pt.d_taylor_exact << ","
                << pt.d_fvm_stress << "\n";
        }
        for (const auto& pt : obl.deformation_curve) {
            dfs << "Oblate_R0p2_S2," << pt.ca_e << "," << pt.d_taylor_exact << ","
                << pt.d_fvm_stress << "\n";
        }
        std::cout << "      EHD Prolate E-field err=" << pro.core_field_rel_err
                  << ", v_pole=" << pro.pole_radial_vel
                  << " | Oblate v_pole=" << obl.pole_radial_vel << "\n";

        HybridMesh mbat = HybridMesh::build_hybrid_box(34, 34, 0.040, 0.040, 0.03);
        auto b_dry = solve_battery_pcm_cooling(mbat, BatteryCoolingMode::DrySensibleAir,
                                               360.0, 5.0, pool);
        auto b_pcm =
            solve_battery_pcm_cooling(mbat, BatteryCoolingMode::PurePCM, 360.0, 5.0, pool);
        auto b_hyb = solve_battery_pcm_cooling(mbat, BatteryCoolingMode::HybridPCMLiquid,
                                               360.0, 5.0, pool);

        mbat.write_vtk("results/battery_hybrid_pcm.vtk",
                       {{"temperature_K", b_hyb.temperature},
                        {"melt_fraction", b_hyb.melt_fraction}},
                       {{"melt_velocity", b_hyb.velocity}});

        std::ofstream bfs("results/battery_pcm_history.csv");
        bfs << "mode,time_s,peak_temp_K,mean_cell_temp_K,mean_pcm_melt_frac\n"
            << std::setprecision(8);
        auto dump_bat = [&](const std::string& label, const BatteryPCMResult& r) {
            for (const auto& h : r.history) {
                bfs << label << "," << h.time_s << "," << h.peak_temp_K << ","
                    << h.mean_cell_temp_K << "," << h.mean_pcm_melt_frac << "\n";
            }
        };
        dump_bat("DrySensibleAir", b_dry);
        dump_bat("PurePCM", b_pcm);
        dump_bat("HybridPCMLiquid", b_hyb);
        std::cout << "      Battery 3C Peak T: Dry=" << b_dry.peak_temp_K
                  << " K, PurePCM=" << b_pcm.peak_temp_K
                  << " K, Hybrid=" << b_hyb.peak_temp_K << " K\n";
    }
    } // end if (!scaling_only)

    // -------------------------------------------------------------------------
    // 5. Multi-Core Parallel Strong Scaling & Halo-Exchange Study (1, 2, 4, 8 Threads)
    // -------------------------------------------------------------------------
    std::cout << "\n[5/5] Running Multi-Core Parallel Strong-Scaling Benchmark (1..8 Threads)...\n";
    {
        HybridMesh mbig = HybridMesh::build_hybrid_box(240, 240, 1.0, 1.0, 0.12);
        const int nc = static_cast<int>(mbig.cells.size());
        WLSQGradient wlsq_big(mbig);

        std::vector<double> phi_in(static_cast<size_t>(nc), 1.0);
        for (int i = 0; i < nc; ++i) {
            phi_in[static_cast<size_t>(i)] =
                0.5 + 0.4 * std::sin(kPi * mbig.cells[static_cast<size_t>(i)].centroid.x) *
                          std::cos(kPi * mbig.cells[static_cast<size_t>(i)].centroid.y);
        }

        // Fused parallel unstructured FVM operator:
        // Pass 1: Pre-inverted CSR WLSQ cell gradient reconstruction
        // Pass 2: Lock-free cell-wise non-orthogonal skewness + cross-diffusion + nonlinear
        //         Arrhenius/radiation multiphysics source residual assembly
        auto fused_fvm_step = [&](ThreadPool& tp, const std::vector<Vec2>& grad,
                                  std::vector<double>& res_out) {
            tp.parallel_for(nc, [&](int c) {
                const Cell& cell = mbig.cells[static_cast<size_t>(c)];
                double phi_P = phi_in[static_cast<size_t>(c)];
                const Vec2& gP = grad[static_cast<size_t>(c)];
                double gamma_P = 0.15 * (1.0 + 0.4 * phi_P * phi_P);
                double flux_sum = 0.0;

                for (size_t k = 0; k < cell.faces.size(); ++k) {
                    const Face& f = mbig.faces[static_cast<size_t>(cell.faces[k])];
                    double sgn = cell.face_signs[k];
                    Vec2 Sf = f.area_vec * sgn;
                    Vec2 vel{1.2 * std::sin(kPi * f.centroid.x),
                             -0.8 * std::cos(kPi * f.centroid.y)};
                    double mdot = dot(vel, Sf);

                    if (!f.is_boundary) {
                        int N = (f.owner == c) ? f.neighbor : f.owner;
                        double phi_N = phi_in[static_cast<size_t>(N)];
                        const Vec2& gN = grad[static_cast<size_t>(N)];
                        double lam = (f.owner == c) ? f.interp_lambda : (1.0 - f.interp_lambda);
                        Vec2 gf = gP * (1.0 - lam) + gN * lam;
                        double phi_f = (1.0 - lam) * phi_P + lam * phi_N + dot(gf, f.skew_vec);
                        double gamma_f = 0.15 * (1.0 + 0.4 * phi_f * phi_f);
                        double diff = gamma_f * ((phi_N - phi_P) * (f.E_mag / f.dist_PN) +
                                                 sgn * dot(gf, f.T_vec));
                        flux_sum += mdot * phi_f - diff;
                    } else {
                        double diff = gamma_P * ((0.5 - phi_P) * (f.E_mag / f.dist_PN) +
                                                 dot(gP, f.T_vec));
                        flux_sum += mdot * 0.5 - diff;
                    }
                }
                double rad_react =
                    cell.volume * (1.8 * std::exp(-2.5 / (phi_P + 0.5)) + 0.12 * std::pow(phi_P, 4));
                res_out[static_cast<size_t>(c)] = flux_sum - rad_react;
            });
        };

        const int sweeps = 90;
        double t1_ms = 0.0;
        std::ofstream sfs("results/parallel_scaling.csv");
        sfs << "threads,num_cells,num_faces,edge_cuts,wall_ms,speedup,efficiency_pct,"
               "mcu_per_sec\n"
            << std::setprecision(6);

        for (int nt : {1, 2, 4, 8}) {
            ThreadPool tpool(nt);
            DomainPartition part = DomainPartition::build_2d_partition(mbig, nt);
            std::vector<Vec2> grad_out(static_cast<size_t>(nc));
            std::vector<double> res_out(static_cast<size_t>(nc), 0.0);

            wlsq_big.compute(phi_in, grad_out, tpool);
            fused_fvm_step(tpool, grad_out, res_out);

            auto t_start = std::chrono::steady_clock::now();
            for (int s = 0; s < sweeps; ++s) {
                wlsq_big.compute(phi_in, grad_out, tpool);
                fused_fvm_step(tpool, grad_out, res_out);
            }
            auto t_end = std::chrono::steady_clock::now();
            double ms =
                std::chrono::duration<double, std::milli>(t_end - t_start).count();
            if (nt == 1) t1_ms = ms;
            double speedup = t1_ms / std::max(ms, 1e-9);
            double eff = 100.0 * speedup / static_cast<double>(nt);
            double mcups = (2.0 * static_cast<double>(sweeps) * static_cast<double>(nc) /
                            1.0e6) /
                           (ms / 1000.0);

            if (std::isnan(res_out[0])) std::cerr << "NaN\n";
            sfs << nt << "," << nc << "," << mbig.faces.size() << "," << part.edge_cuts
                << "," << ms << "," << speedup << "," << eff << "," << mcups << "\n";
            std::cout << "      Threads=" << nt << " | Cells=" << nc
                      << " | Wall=" << ms << " ms | Speedup=" << speedup
                      << "x | Throughput=" << mcups << " MCUPS\n";
        }
    }

    // -------------------------------------------------------------------------
    // 6. MIT-Grade C++20 Frontier Extensions: RCM, Dual<double> AD & MUSCL HLL
    // -------------------------------------------------------------------------
    std::cout << "\n[6/6] Running C++20 MIT-Grade Frontier Modules (RCM, Dual-AD, MUSCL-HLL)...\n";
    {
        HybridMesh m_rcm = HybridMesh::build_square_cylinder_enclosure(36, 0.25);
        RCMResult rcm = compute_rcm_reordering(m_rcm);
        std::ofstream rfs("results/mit_rcm_bandwidth.csv");
        rfs << "num_cells,cad_block_bandwidth,natural_bandwidth,rcm_bandwidth,compression_ratio\n"
            << m_rcm.cells.size() << "," << rcm.original_bandwidth << ","
            << rcm.natural_bandwidth << "," << rcm.rcm_bandwidth << ","
            << std::setprecision(6) << rcm.compression_ratio << "\n";

        HybridMesh m_ad = HybridMesh::build_hybrid_box(20, 20, 1.0, 1.0, 0.12);
        std::ofstream afs("results/mit_dual_autodiff.csv");
        afs << "gamma,objective_J,dJ_dgamma_dual,dJ_dgamma_fd,rel_err\n" << std::setprecision(12);
        for (double g : {0.15, 0.25, 0.40}) {
            auto ad = solve_differentiable_thermal_fvm(m_ad, g);
            double eps = 1e-6;
            auto fp = solve_differentiable_thermal_fvm(m_ad, g + eps);
            auto fm = solve_differentiable_thermal_fvm(m_ad, g - eps);
            double fd = (fp.objective_J - fm.objective_J) / (2.0 * eps);
            double rerr = std::fabs(ad.dJ_dgamma - fd) / std::max(std::fabs(fd), 1e-12);
            afs << g << "," << ad.objective_J << "," << ad.dJ_dgamma << "," << fd << "," << rerr
                << "\n";
        }

        SodShockResult sod = solve_muscl_venkatakrishnan_sod(240, 0.20);
        std::ofstream pfs("results/mit_sod_shock_muscl.csv");
        pfs << "x,rho_sim,rho_exact,u_sim,p_sim\n" << std::setprecision(8);
        for (const auto& pt : sod.profile) {
            pfs << pt.x << "," << pt.rho_sim << "," << pt.rho_exact << "," << pt.u_sim << ","
                << pt.p_sim << "\n";
        }
        std::cout << "      RCM Bandwidth: " << rcm.original_bandwidth << " -> "
                  << rcm.rcm_bandwidth << " (" << rcm.compression_ratio
                  << "x) | Sod MUSCL L1 err=" << sod.density_l1_err << "\n";
    }

    std::cout << "\nAll AnuPravaha-X multiphysics benchmarks & VTK exports completed.\n";
    return 0;
}
