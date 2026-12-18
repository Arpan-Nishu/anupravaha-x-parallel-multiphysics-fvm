#include "anupravaha/fvm_scalar.hpp"

#include <algorithm>
#include <cmath>

#include "anupravaha/gradient.hpp"
#include "anupravaha/linalg.hpp"

namespace anupravaha {

namespace {

constexpr double kPi = 3.14159265358979323846;

double integrate_cell_source(const HybridMesh& mesh, const Cell& c,
                             const std::function<double(double, double)>& source_fn) {
    const size_t m = c.vertices.size();
    Vec2 vm{0.0, 0.0};
    for (int vid : c.vertices) vm += mesh.vertices[static_cast<size_t>(vid)];
    vm = vm * (1.0 / static_cast<double>(m));

    double total = 0.0;
    for (size_t k = 0; k < m; ++k) {
        const Vec2& a = mesh.vertices[static_cast<size_t>(c.vertices[k])];
        const Vec2& b = mesh.vertices[static_cast<size_t>(c.vertices[(k + 1) % m])];
        double area = 0.5 * std::fabs(cross2d(a - vm, b - vm));
        // 3-point mid-edge Gauss rule (degree-2 exact on every sub-triangle)
        Vec2 m1 = (vm + a) * 0.5;
        Vec2 m2 = (a + b) * 0.5;
        Vec2 m3 = (b + vm) * 0.5;
        total += (area / 3.0) *
                 (source_fn(m1.x, m1.y) + source_fn(m2.x, m2.y) + source_fn(m3.x, m3.y));
    }
    return total;
}

}  // namespace

std::vector<double> solve_convection_diffusion_mms(
    const HybridMesh& mesh, double gamma, const Vec2& velocity,
    const std::function<double(double, double)>& exact_fn,
    const std::function<double(double, double)>& source_fn,
    bool enable_nonortho_correction, ThreadPool& pool, int* total_krylov_iters) {
    const int nc = static_cast<int>(mesh.cells.size());
    WLSQGradient wlsq(mesh);

    // Assemble time-invariant implicit matrix (first-order upwind + orthogonal diffusion)
    CSRBuilder builder(nc);
    std::vector<double> base_rhs(static_cast<size_t>(nc), 0.0);
    for (int c = 0; c < nc; ++c) {
        base_rhs[static_cast<size_t>(c)] =
            integrate_cell_source(mesh, mesh.cells[static_cast<size_t>(c)], source_fn);
    }

    for (const auto& f : mesh.faces) {
        double mdot = dot(velocity, f.area_vec);
        if (!f.is_boundary) {
            int P = f.owner;
            int N = f.neighbor;
            double Df = enable_nonortho_correction ? (gamma * f.E_mag / f.dist_PN)
                                                   : (gamma * f.area / f.dist_PN);
            double m_pos = std::max(mdot, 0.0);
            double m_neg = std::max(-mdot, 0.0);

            // Row P: (Df + m_pos)*phi_P + (-Df - m_neg)*phi_N
            builder.add(P, P, Df + m_pos);
            builder.add(P, N, -Df - m_neg);

            // Row N (flux outward from N is -flux_P): (Df + m_neg)*phi_N + (-Df - m_pos)*phi_P
            builder.add(N, N, Df + m_neg);
            builder.add(N, P, -Df - m_pos);
        } else {
            int P = f.owner;
            double Db = enable_nonortho_correction ? (gamma * f.E_mag / f.dist_PN)
                                                   : (gamma * f.area / f.dist_PN);
            double phi_b = exact_fn(f.centroid.x, f.centroid.y);
            builder.add(P, P, Db);
            base_rhs[static_cast<size_t>(P)] += Db * phi_b - mdot * phi_b;
        }
    }

    CSRMatrix A = builder.finalize();
    std::vector<double> phi(static_cast<size_t>(nc), 0.0);
    std::vector<Vec2> grad_phi(static_cast<size_t>(nc), {0.0, 0.0});
    std::vector<double> rhs(static_cast<size_t>(nc), 0.0);

    const int outer_sweeps = enable_nonortho_correction ? 12 : 8;
    int krylov_total = 0;

    for (int sweep = 0; sweep < outer_sweeps; ++sweep) {
        rhs = base_rhs;
        if (sweep > 0) {
            wlsq.compute(phi, grad_phi, pool);
            for (const auto& f : mesh.faces) {
                double mdot = dot(velocity, f.area_vec);
                if (!f.is_boundary) {
                    int P = f.owner;
                    int N = f.neighbor;
                    double phi_P = phi[static_cast<size_t>(P)];
                    double phi_N = phi[static_cast<size_t>(N)];
                    double phi_upw = (mdot >= 0.0) ? phi_P : phi_N;

                    double phi_high = 0.0;
                    double cross_diff = 0.0;
                    if (enable_nonortho_correction) {
                        double lam = f.interp_lambda;
                        Vec2 grad_f = grad_phi[static_cast<size_t>(P)] * (1.0 - lam) +
                                      grad_phi[static_cast<size_t>(N)] * lam;
                        phi_high = (1.0 - lam) * phi_P + lam * phi_N + dot(grad_f, f.skew_vec);
                        cross_diff = gamma * dot(grad_f, f.T_vec);
                    } else {
                        phi_high = 0.5 * (phi_P + phi_N);
                        cross_diff = 0.0;
                    }

                    double def_corr = -mdot * (phi_high - phi_upw) + cross_diff;
                    rhs[static_cast<size_t>(P)] += def_corr;
                    rhs[static_cast<size_t>(N)] -= def_corr;
                } else if (enable_nonortho_correction) {
                    int P = f.owner;
                    rhs[static_cast<size_t>(P)] +=
                        gamma * dot(grad_phi[static_cast<size_t>(P)], f.T_vec);
                }
            }
        }

        std::vector<double> phi_prev = phi;
        auto st = solve_bicgstab(A, rhs, phi, 1e-11, 600, pool);
        krylov_total += st.iterations;

        // Mild deferred-correction relaxation if needed for tight convergence
        double diff_norm = 0.0;
        for (int i = 0; i < nc; ++i) {
            size_t idx = static_cast<size_t>(i);
            phi[idx] = 0.85 * phi[idx] + 0.15 * phi_prev[idx];
            double d = phi[idx] - phi_prev[idx];
            diff_norm += d * d;
        }
        if (sweep > 2 && std::sqrt(diff_norm / std::max(1, nc)) < 1e-11) {
            break;
        }
    }

    if (total_krylov_iters) *total_krylov_iters = krylov_total;
    return phi;
}

std::vector<MMSLevelResult> run_mms_convergence_study(
    const std::vector<int>& base_resolutions, double skew_amp,
    bool enable_nonortho_correction, ThreadPool& pool) {
    const Vec2 vel{1.2, -0.8};
    const double gamma = 0.15;

    auto exact_fn = [](double x, double y) {
        return std::sin(kPi * x) * std::sin(kPi * y) +
               0.25 * std::cos(kPi * x) * std::sin(kPi * y) + 0.5;
    };
    auto source_fn = [&](double x, double y) {
        double dphidx = kPi * std::cos(kPi * x) * std::sin(kPi * y) -
                        0.25 * kPi * std::sin(kPi * x) * std::sin(kPi * y);
        double dphidy = kPi * std::sin(kPi * x) * std::cos(kPi * y) +
                        0.25 * kPi * std::cos(kPi * x) * std::cos(kPi * y);
        double lap = -2.0 * kPi * kPi * (std::sin(kPi * x) * std::sin(kPi * y) +
                                         0.25 * std::cos(kPi * x) * std::sin(kPi * y));
        return vel.x * dphidx + vel.y * dphidy - gamma * lap;
    };

    std::vector<MMSLevelResult> results;
    for (size_t lvl = 0; lvl < base_resolutions.size(); ++lvl) {
        int nb = base_resolutions[lvl];
        HybridMesh mesh = HybridMesh::build_hybrid_box(nb, nb, 1.0, 1.0, skew_amp);
        int krylov_iters = 0;
        std::vector<double> phi = solve_convection_diffusion_mms(
            mesh, gamma, vel, exact_fn, source_fn, enable_nonortho_correction, pool,
            &krylov_iters);

        double err_l2_sq = 0.0;
        double total_vol = 0.0;
        double err_linf = 0.0;
        for (size_t c = 0; c < mesh.cells.size(); ++c) {
            const auto& cell = mesh.cells[c];
            double ex = exact_fn(cell.centroid.x, cell.centroid.y);
            double e = std::fabs(phi[c] - ex);
            err_l2_sq += cell.volume * e * e;
            total_vol += cell.volume;
            if (e > err_linf) err_linf = e;
        }

        MMSLevelResult r;
        r.n_base = nb;
        r.num_cells = static_cast<int>(mesh.cells.size());
        r.num_tri = mesh.num_triangles;
        r.num_quad = mesh.num_quads;
        r.h = mesh.characteristic_h();
        r.l2_error = std::sqrt(err_l2_sq / std::max(total_vol, 1e-30));
        r.linf_error = err_linf;
        r.outer_iters = krylov_iters;

        if (lvl > 0) {
            const auto& prev = results[lvl - 1];
            double log_h = std::log(prev.h / r.h);
            r.order_l2 = std::log(prev.l2_error / r.l2_error) / log_h;
            r.order_linf = std::log(prev.linf_error / r.linf_error) / log_h;
        }
        results.push_back(r);
    }
    return results;
}

}  // namespace anupravaha
