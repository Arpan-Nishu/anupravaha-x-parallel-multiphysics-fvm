#pragma once

#include <string>
#include <vector>

#include "anupravaha/linalg.hpp"
#include "anupravaha/mesh.hpp"
#include "anupravaha/parallel.hpp"

namespace anupravaha {

// =============================================================================
// 1. Coupled Level-Set & Volume-of-Fluid (`CLSVOF`) + CSF Young-Laplace Solver
//    (Brackbill, Kothe & Zemach, JCP 1992; Manik, Dalal & Natarajan, CHT 2017)
// =============================================================================
struct CLSVOFDropletResult {
    int num_cells{0};
    double radius{0.0};
    double sigma{0.0};
    double mean_curvature_interface{0.0};
    double exact_curvature{0.0};
    double delta_p_sim{0.0};
    double delta_p_exact{0.0};
    double laplace_rel_error{0.0};
    double vof_mass_rel_drift{0.0};
};

CLSVOFDropletResult solve_clsvof_young_laplace(const HybridMesh& mesh, double radius,
                                               double sigma, ThreadPool& pool,
                                               const std::string& vtk_out = "");

// =============================================================================
// 2. Immersed Boundary Method (`IBM`) Bluff vs. TIH Deep-Sea Micro-AUV Hull Drag
//    (Mittal & Iaccarino, Annu. Rev. Fluid Mech. 2005; Myring 1976 Hull Profile)
// =============================================================================
struct IBMAUVResult {
    int num_cells{0};
    double cd_bluff_cylinder{0.0};
    double cd_myring_auv_hull{0.0};
    double drag_reduction_pct{0.0};
    double max_mass_residual{0.0};
};

IBMAUVResult solve_ibm_micro_auv_hull_comparison(const HybridMesh& mesh, double re_d,
                                                 ThreadPool& pool,
                                                 const std::string& vtk_out = "");

// =============================================================================
// 3. Synchronization-Free Chebyshev-Polynomial AMG-PCG (`ChebyshevAMG`)
//    (Adams, Brezina, Hu & Tuminaro, J. Comput. Phys. 188, 593-610, 2003)
// =============================================================================
struct ChebyshevAMGStats {
    int jacobi_pcg_iters{0};
    int standard_amg_iters{0};
    int chebyshev_amg_iters{0};
    double gershgorin_lambda_max{0.0};
    double speedup_over_jacobi{0.0};
    double max_solution_diff{0.0};
};

ChebyshevAMGStats benchmark_chebyshev_polynomial_amg(const HybridMesh& mesh, int cheb_degree,
                                                     ThreadPool& pool);

// =============================================================================
// 4. Native C++20 Spectral 2D Fourier Neural Operator (`FNO2D`) Surrogate
//    (Li et al., ICLR 2021 — Pure C++20 Spectral Modal Convolution + FVM Train)
// =============================================================================
struct CppFNO2DStats {
    int grid_n{0};
    int modes_kept{0};
    int num_test_samples{0};
    double mean_rel_l2_error{0.0};
    double fvm_solve_ms{0.0};
    double fno_infer_ms{0.0};
    double inference_speedup{0.0};
};

CppFNO2DStats benchmark_cpp20_spectral_fno2d(int grid_n, int modes_k, ThreadPool& pool);

// =============================================================================
// 5. Closed-Loop Unstructured Discrete-Adjoint Thermal Topology Optimizer
//    (SIMP Optimality-Criteria Conductive Fin Tree Synthesis, Bendsoe & Sigmund)
// =============================================================================
struct AdjointTopOptResult {
    int num_cells{0};
    int opt_iterations{0};
    double volume_fraction_target{0.0};
    double volume_fraction_final{0.0};
    double initial_compliance_J{0.0};
    double final_compliance_J{0.0};
    double compliance_reduction_pct{0.0};
    std::vector<double> compliance_history;
    std::vector<double> design_density;
};

AdjointTopOptResult solve_adjoint_thermal_topology_optimization(
    const HybridMesh& mesh, double vol_frac, int num_iters, ThreadPool& pool,
    const std::string& vtk_out = "");

}  // namespace anupravaha
