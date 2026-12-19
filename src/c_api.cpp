#include "anupravaha/c_api.h"

#include <algorithm>
#include <cmath>

#include "anupravaha/amg_adjoint.hpp"
#include "anupravaha/gradient.hpp"
#include "anupravaha/mesh.hpp"
#include "anupravaha/mesh3d.hpp"
#include "anupravaha/mit_frontier.hpp"
#include "anupravaha/parallel.hpp"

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

}  // extern "C"
