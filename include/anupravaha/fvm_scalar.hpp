#pragma once

#include <functional>
#include <vector>

#include "anupravaha/mesh.hpp"
#include "anupravaha/parallel.hpp"

namespace anupravaha {

struct MMSLevelResult {
    int n_base{0};
    int num_cells{0};
    int num_tri{0};
    int num_quad{0};
    double h{0.0};
    double l2_error{0.0};
    double linf_error{0.0};
    double order_l2{0.0};
    double order_linf{0.0};
    int outer_iters{0};
};

std::vector<double> solve_convection_diffusion_mms(
    const HybridMesh& mesh, double gamma, const Vec2& velocity,
    const std::function<double(double, double)>& exact_fn,
    const std::function<double(double, double)>& source_fn,
    bool enable_nonortho_correction, ThreadPool& pool, int* total_krylov_iters = nullptr);

std::vector<MMSLevelResult> run_mms_convergence_study(
    const std::vector<int>& base_resolutions, double skew_amp,
    bool enable_nonortho_correction, ThreadPool& pool);

}  // namespace anupravaha
