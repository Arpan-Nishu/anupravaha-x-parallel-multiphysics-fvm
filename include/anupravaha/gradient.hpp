#pragma once

#include <vector>

#include "anupravaha/mesh.hpp"
#include "anupravaha/parallel.hpp"

namespace anupravaha {

// CSR-precomputed Weighted Least-Squares (WLSQ) gradient operator over vertex-sharing cell stencils
class WLSQGradient {
public:
    explicit WLSQGradient(const HybridMesh& mesh);

    void compute(const std::vector<double>& phi, std::vector<Vec2>& grad_out,
                 ThreadPool& pool) const;

private:
    int num_cells_{0};
    std::vector<int> row_ptr_;
    std::vector<int> nbr_idx_;
    std::vector<Vec2> weights_;  // Pre-inverted G_P^{-1} * (w_k * dx_k)
};

}  // namespace anupravaha
