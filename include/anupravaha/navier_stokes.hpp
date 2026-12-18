#pragma once

#include <utility>
#include <vector>

#include "anupravaha/mesh.hpp"
#include "anupravaha/parallel.hpp"

namespace anupravaha {

struct CavityProfilePoint {
    double coord{0.0};
    double sim_val{0.0};
    double ghia_val{0.0};
};

struct CavityResult {
    double reynolds{100.0};
    int outer_iters{0};
    double final_mass_residual{0.0};
    double ghia_u_rmse{0.0};
    double ghia_v_rmse{0.0};
    std::vector<Vec2> velocity;
    std::vector<double> pressure;
    std::vector<CavityProfilePoint> u_centerline;  // u(0.5, y)
    std::vector<CavityProfilePoint> v_centerline;  // v(x, 0.5)
};

struct NaturalConvectionResult {
    double rayleigh{1e4};
    double prandtl{0.71};
    int outer_iters{0};
    double nu_hot{0.0};
    double q_hot{0.0};
    double q_cold{0.0};
    double energy_balance_rel_err{0.0};
    double max_velocity{0.0};
    std::vector<Vec2> velocity;
    std::vector<double> pressure;
    std::vector<double> temperature;
};

// Reusable generic steady collocated Rhie-Chow SIMPLE incompressible flow solver with arbitrary body force
struct FlowState {
    std::vector<Vec2> u;
    std::vector<double> p;
    std::vector<double> mdot;
    int outer_iters{0};
    double mass_residual{0.0};
};

FlowState solve_incompressible_simple(
    const HybridMesh& mesh, double nu, const std::vector<Vec2>& body_force,
    bool moving_top_lid, double lid_u, int max_outer_iters, double mass_tol,
    ThreadPool& pool);

CavityResult solve_lid_driven_cavity(const HybridMesh& mesh, double reynolds,
                                     int max_outer_iters, double mass_tol,
                                     ThreadPool& pool);

NaturalConvectionResult solve_natural_convection_cylinder(
    const HybridMesh& mesh, double rayleigh, double prandtl, int max_outer_iters,
    double tol, ThreadPool& pool);

}  // namespace anupravaha
