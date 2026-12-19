#pragma once

#include <string>
#include <vector>

#include "anupravaha/linalg.hpp"
#include "anupravaha/mesh.hpp"
#include "anupravaha/parallel.hpp"

namespace anupravaha {

// =============================================================================
// 1. Conforming Red-Green Unstructured Hybrid Adaptive Mesh Refinement (`AMR`)
//    with Kelly Face-Gradient-Jump Error Estimator (Kelly et al., IJNME 1983)
// =============================================================================
struct AMRBenchmarkResult {
    int coarse_cells{0};
    int amr_cells{0};
    int uniform_fine_cells{0};
    double max_gcl_amr{0.0};
    double l2_err_coarse{0.0};
    double l2_err_amr{0.0};
    double error_reduction_factor{0.0};
    HybridMesh refined_mesh;
};

AMRBenchmarkResult solve_kelly_conforming_amr_poisson(int n_base, double refine_frac,
                                                      ThreadPool& pool,
                                                      const std::string& vtk_out = "");

// =============================================================================
// 2. Coupled Conductive-Convective & P1 Participating-Media Radiation FVM
//    with Marshak Emissive Boundary Conditions (Modest, 2013)
// =============================================================================
struct P1RadiationResult {
    int num_cells{0};
    double nu_pure_conduction{0.0};
    double nu_total_p1_radiation{0.0};
    double radiative_enhancement_ratio{0.0};
    double global_heat_balance_rel_err{0.0};
    std::vector<double> temperature;
    std::vector<double> incident_G;
};

P1RadiationResult solve_p1_radiative_convective_fvm(const HybridMesh& mesh, double kappa_abs,
                                                    double wall_emissivity, ThreadPool& pool,
                                                    const std::string& vtk_out = "");

// =============================================================================
// 3. Magnetohydrodynamic (`MHD`) Hartmann Liquid-Metal Channel FVM Solver
//    Validated against Exact Hyperbolic Hartmann Profile (Hartmann, 1937)
// =============================================================================
struct MHDHartmannResult {
    int num_cells{0};
    double hartmann_number{0.0};
    double centerline_ratio_sim{0.0};
    double profile_rel_l2_error{0.0};
    std::vector<double> y_coords;
    std::vector<double> u_norm_sim;
    std::vector<double> u_norm_exact;
};

MHDHartmannResult solve_mhd_hartmann_channel_fvm(int ny_cells, double ha_number,
                                                 ThreadPool& pool);

// =============================================================================
// 4. High-Order Modal Legendre P^2 Discontinuous Galerkin (`RKDG-P2`) Solver
//    with 3-Stage SSP-RK3 Time Integration (Cockburn & Shu, Math. Comput. 1989)
// =============================================================================
struct DGP2ConvergenceResult {
    double err_coarse_p2{0.0};
    double err_fine_p2{0.0};
    double err_fine_fvm1{0.0};
    double observed_order_p2{0.0};
    double accuracy_gain_over_fvm1{0.0};
};

DGP2ConvergenceResult benchmark_modal_dg_p2_ssprk3(int n_coarse, int n_fine);

// =============================================================================
// 5. Mixed-Precision `FP32`-Preconditioned `FP64` Iterative-Refinement Solver
//    50% Preconditioner Memory Reduction with Full `FP64` Machine Accuracy
// =============================================================================
struct MixedPrecisionStats {
    int num_cells{0};
    int outer_fp64_iters{0};
    double final_fp64_residual{0.0};
    double parity_diff_vs_fp64{0.0};
    double memory_saving_pct{0.0};
};

MixedPrecisionStats benchmark_mixed_precision_fp32_fp64_solver(const HybridMesh& mesh,
                                                               ThreadPool& pool);

}  // namespace anupravaha
