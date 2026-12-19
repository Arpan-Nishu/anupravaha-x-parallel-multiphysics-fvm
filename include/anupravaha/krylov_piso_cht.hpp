#pragma once

#include <string>
#include <vector>

#include "anupravaha/linalg.hpp"
#include "anupravaha/mesh.hpp"
#include "anupravaha/mesh3d.hpp"
#include "anupravaha/parallel.hpp"

namespace anupravaha {

// =============================================================================
// 1. Zero-Fill Incomplete LU (`CSR_ILU0`) + Right-Preconditioned `GMRES(m)`
//    (Saad & Schultz, SIAM J. Sci. Stat. Comput. 7, 856-869, 1986; Saad 2003)
// =============================================================================
class CSR_ILU0 {
public:
    CSR_ILU0() = default;
    explicit CSR_ILU0(const CSRMatrix& A);

    void factorize(const CSRMatrix& A);
    void apply(const std::vector<double>& r, std::vector<double>& z) const;

private:
    int n_{0};
    std::vector<int> row_ptr_;
    std::vector<int> col_idx_;
    std::vector<int> diag_ptr_;
    std::vector<double> lu_vals_;
};

struct GMRESStats {
    int iterations{0};
    int restarts{0};
    double initial_residual{0.0};
    double final_residual{0.0};
    bool converged{false};
    std::vector<double> residual_history;
};

GMRESStats solve_gmres(const CSRMatrix& A, const std::vector<double>& b,
                       std::vector<double>& x, int restart_m, double tol, int max_iter,
                       const CSR_ILU0* ilu0_precond, ThreadPool& pool);

// =============================================================================
// 2. Time-Accurate Unsteady 2-Stage `PISO` Navier-Stokes Solver (Issa, JCP 1986)
//    Validated on Exact Analytical Confined Taylor-Green Standing Vortex Decay
// =============================================================================
struct UnsteadyPISOResult {
    int num_cells{0};
    int num_steps{0};
    double final_time{0.0};
    double ke_initial{0.0};
    double ke_final_sim{0.0};
    double ke_final_exact{0.0};
    double ke_rel_error{0.0};
    double velocity_l2_error{0.0};
    double max_mass_divergence{0.0};
    std::vector<double> time_history;
    std::vector<double> ke_sim_history;
    std::vector<double> ke_exact_history;
};

UnsteadyPISOResult solve_unsteady_piso_taylor_green(const HybridMesh& mesh, double nu,
                                                    double dt, int num_steps,
                                                    ThreadPool& pool,
                                                    const std::string& vtk_out = "");

// =============================================================================
// 3. Monolithic Unstructured Conjugate Heat Transfer (`CHT`) Solid-Fluid FVM
//    Exact Harmonic Conductance across Solid-Fluid Interfaces (Patankar, 1980)
// =============================================================================
struct CHTResult {
    int num_cells{0};
    int solid_cells{0};
    int fluid_cells{0};
    double interface_temp_mean{0.0};
    double interface_temp_exact_1d{0.0};
    double q_bottom_hot{0.0};
    double q_interface_s2f{0.0};
    double q_top_cold_plus_outflow{0.0};
    double flux_conservation_rel_err{0.0};
    std::vector<double> temperature;
};

CHTResult solve_conjugate_heat_transfer_fvm(const HybridMesh& mesh, double k_solid,
                                            double k_fluid, double u_max_coolant,
                                            ThreadPool& pool,
                                            const std::string& vtk_out = "");

// =============================================================================
// 4. Native 3D Gmsh `.msh` v2.2 ASCII CAD Importer & Exporter (Wedge + Hex)
// =============================================================================
void export_gmsh_3d_msh2(const HybridMesh3D& mesh, const std::string& filepath);
HybridMesh3D import_gmsh_3d_msh2(const std::string& filepath);

}  // namespace anupravaha
