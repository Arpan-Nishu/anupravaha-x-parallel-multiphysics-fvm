#include "anupravaha/gradient.hpp"

#include <algorithm>
#include <cmath>

namespace anupravaha {

WLSQGradient::WLSQGradient(const HybridMesh& mesh)
    : num_cells_(static_cast<int>(mesh.cells.size())) {
    std::vector<std::vector<int>> vert_to_cells(mesh.vertices.size());
    for (const auto& c : mesh.cells) {
        for (int vid : c.vertices) {
            vert_to_cells[static_cast<size_t>(vid)].push_back(c.id);
        }
    }

    row_ptr_.assign(static_cast<size_t>(num_cells_ + 1), 0);
    std::vector<int> stencil;
    stencil.reserve(16);

    for (int p = 0; p < num_cells_; ++p) {
        row_ptr_[static_cast<size_t>(p)] = static_cast<int>(nbr_idx_.size());
        stencil.clear();
        for (int vid : mesh.cells[static_cast<size_t>(p)].vertices) {
            for (int q : vert_to_cells[static_cast<size_t>(vid)]) {
                if (q != p) stencil.push_back(q);
            }
        }
        std::sort(stencil.begin(), stencil.end());
        stencil.erase(std::unique(stencil.begin(), stencil.end()), stencil.end());

        const Vec2& xP = mesh.cells[static_cast<size_t>(p)].centroid;
        double g11 = 0.0, g12 = 0.0, g22 = 0.0;
        for (int q : stencil) {
            Vec2 dx = mesh.cells[static_cast<size_t>(q)].centroid - xP;
            double d2 = std::max(norm2(dx), 1e-30);
            double w = 1.0 / d2;
            g11 += w * dx.x * dx.x;
            g12 += w * dx.x * dx.y;
            g22 += w * dx.y * dx.y;
        }
        double det = g11 * g22 - g12 * g12;
        double inv11 = 0.0, inv12 = 0.0, inv22 = 0.0;
        if (std::fabs(det) > 1e-30) {
            inv11 = g22 / det;
            inv12 = -g12 / det;
            inv22 = g11 / det;
        }

        for (int q : stencil) {
            Vec2 dx = mesh.cells[static_cast<size_t>(q)].centroid - xP;
            double w = 1.0 / std::max(norm2(dx), 1e-30);
            Vec2 coeff{w * (inv11 * dx.x + inv12 * dx.y),
                       w * (inv12 * dx.x + inv22 * dx.y)};
            nbr_idx_.push_back(q);
            weights_.push_back(coeff);
        }
    }
    row_ptr_[static_cast<size_t>(num_cells_)] = static_cast<int>(nbr_idx_.size());
}

void WLSQGradient::compute(const std::vector<double>& phi, std::vector<Vec2>& grad_out,
                           ThreadPool& pool) const {
    if (static_cast<int>(grad_out.size()) != num_cells_) {
        grad_out.resize(static_cast<size_t>(num_cells_));
    }
    pool.parallel_for(num_cells_, [&](int p) {
        size_t pid = static_cast<size_t>(p);
        double phi_P = phi[pid];
        Vec2 g{0.0, 0.0};
        int start = row_ptr_[pid];
        int end = row_ptr_[pid + 1];
        for (int k = start; k < end; ++k) {
            size_t kid = static_cast<size_t>(k);
            double dphi = phi[static_cast<size_t>(nbr_idx_[kid])] - phi_P;
            g.x += weights_[kid].x * dphi;
            g.y += weights_[kid].y * dphi;
        }
        grad_out[pid] = g;
    });
}

}  // namespace anupravaha
