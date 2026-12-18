#pragma once

#include <cmath>
#include <vector>

#include "anupravaha/mesh.hpp"

namespace anupravaha {

// -----------------------------------------------------------------------------
// 1. Reverse Cuthill-McKee (RCM) Cache-Locality Unstructured Bandwidth Reducer
// -----------------------------------------------------------------------------
struct RCMResult {
    int original_bandwidth{0};  // Standard CAD/Gmsh element-block ordering (Tri block -> Quad block)
    int natural_bandwidth{0};   // Row-wise generation bandwidth
    int rcm_bandwidth{0};       // George-Liu Pseudo-Peripheral Reverse Cuthill-McKee bandwidth
    double compression_ratio{1.0};
    std::vector<int> perm;      // old_to_new[c]
};

RCMResult compute_rcm_reordering(const HybridMesh& mesh);

// -----------------------------------------------------------------------------
// 2. C++20 Forward-Mode Dual<double> Automatic Differentiation for Unstructured FVM
// -----------------------------------------------------------------------------
struct Dual {
    double val{0.0};
    double dot{0.0};

    constexpr Dual() = default;
    constexpr Dual(double v, double d = 0.0) : val(v), dot(d) {}

    constexpr Dual operator+(const Dual& o) const { return {val + o.val, dot + o.dot}; }
    constexpr Dual operator-(const Dual& o) const { return {val - o.val, dot - o.dot}; }
    constexpr Dual operator*(const Dual& o) const {
        return {val * o.val, val * o.dot + dot * o.val};
    }
    constexpr Dual operator/(const Dual& o) const {
        double inv = 1.0 / o.val;
        return {val * inv, (dot * o.val - val * o.dot) * inv * inv};
    }
    Dual& operator+=(const Dual& o) {
        val += o.val;
        dot += o.dot;
        return *this;
    }
    Dual& operator-=(const Dual& o) {
        val -= o.val;
        dot -= o.dot;
        return *this;
    }
};

struct DiffFVMResult {
    double gamma_param{0.25};
    double objective_J{0.0};
    double dJ_dgamma{0.0};
    std::vector<double> temperature;
    std::vector<double> sensitivity_dT_dgamma;
};

DiffFVMResult solve_differentiable_thermal_fvm(const HybridMesh& mesh, double gamma_base);

// -----------------------------------------------------------------------------
// 3. 2nd-Order Venkatakrishnan-Limited MUSCL + HLL Compressible Euler Solver
// -----------------------------------------------------------------------------
struct SodProfilePoint {
    double x{0.0};
    double rho_sim{0.0};
    double rho_exact{0.0};
    double u_sim{0.0};
    double p_sim{0.0};
};

struct SodShockResult {
    int num_cells{240};
    double final_time{0.20};
    double density_l1_err{0.0};
    double min_density{0.0};
    double max_density{0.0};
    std::vector<SodProfilePoint> profile;
};

SodShockResult solve_muscl_venkatakrishnan_sod(int num_cells, double t_end);

}  // namespace anupravaha
