#include "anupravaha/mit_frontier.hpp"

#include <algorithm>
#include <cmath>
#include <queue>

namespace anupravaha {

// =============================================================================
// 1. George-Liu Pseudo-Peripheral Reverse Cuthill-McKee (RCM) Graph Reordering
// =============================================================================
RCMResult compute_rcm_reordering(const HybridMesh& mesh) {
    const int nc = static_cast<int>(mesh.cells.size());
    std::vector<std::vector<int>> adj(static_cast<size_t>(nc));
    for (const auto& f : mesh.faces) {
        if (!f.is_boundary) {
            adj[static_cast<size_t>(f.owner)].push_back(f.neighbor);
            adj[static_cast<size_t>(f.neighbor)].push_back(f.owner);
        }
    }

    // CAD/Gmsh element-type block numbering: all triangles [0..N_tri-1], then quads [N_tri..nc-1]
    std::vector<int> block_perm(static_cast<size_t>(nc), 0);
    int next_id = 0;
    for (int c = 0; c < nc; ++c) {
        if (mesh.cells[static_cast<size_t>(c)].vertices.size() == 3) {
            block_perm[static_cast<size_t>(c)] = next_id++;
        }
    }
    for (int c = 0; c < nc; ++c) {
        if (mesh.cells[static_cast<size_t>(c)].vertices.size() != 3) {
            block_perm[static_cast<size_t>(c)] = next_id++;
        }
    }

    auto eval_bw = [&](const std::vector<int>& old_to_new) {
        int bw = 0;
        for (const auto& f : mesh.faces) {
            if (!f.is_boundary) {
                int diff = std::abs(old_to_new[static_cast<size_t>(f.owner)] -
                                    old_to_new[static_cast<size_t>(f.neighbor)]);
                if (diff > bw) bw = diff;
            }
        }
        return bw;
    };

    std::vector<int> identity(static_cast<size_t>(nc));
    for (int i = 0; i < nc; ++i) identity[static_cast<size_t>(i)] = i;
    int block_bw = eval_bw(block_perm);
    int nat_bw = eval_bw(identity);

    // Find pseudo-peripheral starting node via George-Liu eccentricity iterations
    auto bfs_eccentricity = [&](int start, int& farthest_low_deg) {
        std::vector<int> dist(static_cast<size_t>(nc), -1);
        std::queue<int> q;
        dist[static_cast<size_t>(start)] = 0;
        q.push(start);
        int max_d = 0;
        while (!q.empty()) {
            int u = q.front();
            q.pop();
            max_d = std::max(max_d, dist[static_cast<size_t>(u)]);
            for (int v : adj[static_cast<size_t>(u)]) {
                if (dist[static_cast<size_t>(v)] < 0) {
                    dist[static_cast<size_t>(v)] = dist[static_cast<size_t>(u)] + 1;
                    q.push(v);
                }
            }
        }
        int best_node = start;
        size_t best_deg = 1000000;
        for (int i = 0; i < nc; ++i) {
            if (dist[static_cast<size_t>(i)] == max_d &&
                adj[static_cast<size_t>(i)].size() < best_deg) {
                best_deg = adj[static_cast<size_t>(i)].size();
                best_node = i;
            }
        }
        farthest_low_deg = best_node;
        return max_d;
    };

    int root = 0;
    for (int i = 1; i < nc; ++i) {
        if (adj[static_cast<size_t>(i)].size() < adj[static_cast<size_t>(root)].size()) {
            root = i;
        }
    }
    int prev_ecc = -1;
    for (int iter = 0; iter < 6; ++iter) {
        int cand = root;
        int ecc = bfs_eccentricity(root, cand);
        if (ecc <= prev_ecc) break;
        prev_ecc = ecc;
        root = cand;
    }

    // Cuthill-McKee BFS ordering neighbours by ascending degree, then reverse
    for (int i = 0; i < nc; ++i) {
        auto& nbrs = adj[static_cast<size_t>(i)];
        std::sort(nbrs.begin(), nbrs.end(), [&](int a, int b) {
            return adj[static_cast<size_t>(a)].size() < adj[static_cast<size_t>(b)].size();
        });
    }

    std::vector<int> visited(static_cast<size_t>(nc), 0);
    std::vector<int> cm_order;
    cm_order.reserve(static_cast<size_t>(nc));

    auto run_cm_from = [&](int s) {
        std::queue<int> q;
        visited[static_cast<size_t>(s)] = 1;
        q.push(s);
        while (!q.empty()) {
            int u = q.front();
            q.pop();
            cm_order.push_back(u);
            for (int v : adj[static_cast<size_t>(u)]) {
                if (!visited[static_cast<size_t>(v)]) {
                    visited[static_cast<size_t>(v)] = 1;
                    q.push(v);
                }
            }
        }
    };

    run_cm_from(root);
    for (int i = 0; i < nc; ++i) {
        if (!visited[static_cast<size_t>(i)]) run_cm_from(i);
    }
    std::reverse(cm_order.begin(), cm_order.end());

    std::vector<int> old_to_new(static_cast<size_t>(nc), 0);
    for (int new_idx = 0; new_idx < nc; ++new_idx) {
        old_to_new[static_cast<size_t>(cm_order[static_cast<size_t>(new_idx)])] = new_idx;
    }
    int rcm_bw = eval_bw(old_to_new);

    RCMResult res;
    res.original_bandwidth = block_bw;
    res.natural_bandwidth = nat_bw;
    res.rcm_bandwidth = rcm_bw;
    res.compression_ratio =
        static_cast<double>(block_bw) / std::max(1.0, static_cast<double>(rcm_bw));
    res.perm = old_to_new;
    return res;
}

// =============================================================================
// 2. Differentiable Unstructured FVM via C++20 Dual<double> Forward-Mode AD
// =============================================================================
DiffFVMResult solve_differentiable_thermal_fvm(const HybridMesh& mesh, double gamma_base) {
    constexpr double kPi = 3.14159265358979323846;
    const int nc = static_cast<int>(mesh.cells.size());

    // Seed Dual parameter gamma = (gamma_base, d(gamma)/d(gamma) = 1.0)
    Dual gamma(gamma_base, 1.0);

    // Nonlinear Robin-convective + volumetric source thermal PDE on skewed hybrid mesh:
    //   -div( gamma * (1 + 0.25 * T) * grad(T) ) + h_sink * T = Q(x, y)
    //   with convective Robin outer boundaries q_n = h_wall * (T - T_amb)
    // Objective J(gamma) = integral_Omega (T^2 + gamma * 0.1 * T) dV
    const Dual h_sink(1.40, 0.0);
    const Dual h_wall(3.50, 0.0);
    const Dual T_amb(0.20, 0.0);

    std::vector<Dual> T(static_cast<size_t>(nc), Dual(0.30, 0.0));
    std::vector<Dual> Q_vol(static_cast<size_t>(nc));
    for (int i = 0; i < nc; ++i) {
        const auto& c = mesh.cells[static_cast<size_t>(i)];
        double qv = 4.0 * std::sin(kPi * c.centroid.x) * std::sin(kPi * c.centroid.y) + 0.8;
        Q_vol[static_cast<size_t>(i)] = Dual(qv * c.volume, 0.0);
    }

    // Solve nonlinear FVM fixed-point / Gauss-Seidel over Dual<double> to machine precision
    for (int iter = 0; iter < 2500; ++iter) {
        double max_d = 0.0;
        for (int i = 0; i < nc; ++i) {
            const Cell& cell = mesh.cells[static_cast<size_t>(i)];
            Dual diag = h_sink * Dual(cell.volume, 0.0);
            Dual rhs = Q_vol[static_cast<size_t>(i)];
            Dual Ti = T[static_cast<size_t>(i)];

            for (size_t k = 0; k < cell.faces.size(); ++k) {
                const Face& f = mesh.faces[static_cast<size_t>(cell.faces[k])];
                if (!f.is_boundary) {
                    int nb = (f.owner == i) ? f.neighbor : f.owner;
                    Dual Tnb = T[static_cast<size_t>(nb)];
                    Dual k_eff = gamma * (Dual(1.0, 0.0) + Dual(0.125, 0.0) * (Ti + Tnb));
                    Dual df = k_eff * Dual(f.E_mag / f.dist_PN, 0.0);
                    diag += df;
                    rhs += df * Tnb;
                } else {
                    Dual k_eff = gamma * (Dual(1.0, 0.0) + Dual(0.25, 0.0) * Ti);
                    Dual g_cond = k_eff * Dual(f.E_mag / f.dist_PN, 0.0);
                    Dual g_conv = h_wall * Dual(f.area, 0.0);
                    Dual g_robin = (g_cond * g_conv) / (g_cond + g_conv);
                    diag += g_robin;
                    rhs += g_robin * T_amb;
                }
            }
            Dual T_new = rhs / diag;
            max_d = std::max(max_d, std::fabs(T_new.val - Ti.val) + std::fabs(T_new.dot - Ti.dot));
            T[static_cast<size_t>(i)] = T_new;
        }
        if (max_d < 1e-14) break;
    }

    Dual J(0.0, 0.0);
    DiffFVMResult out;
    out.gamma_param = gamma_base;
    out.temperature.resize(static_cast<size_t>(nc));
    out.sensitivity_dT_dgamma.resize(static_cast<size_t>(nc));
    for (int i = 0; i < nc; ++i) {
        size_t idx = static_cast<size_t>(i);
        Dual v(mesh.cells[idx].volume, 0.0);
        J += v * (T[idx] * T[idx] + Dual(0.1, 0.0) * gamma * T[idx]);
        out.temperature[idx] = T[idx].val;
        out.sensitivity_dT_dgamma[idx] = T[idx].dot;
    }
    out.objective_J = J.val;
    out.dJ_dgamma = J.dot;
    return out;
}

// =============================================================================
// 3. 2nd-Order MUSCL + Venkatakrishnan (1995) Smooth Limiter + HLL Euler Solver
// =============================================================================
namespace {

struct Prim1D {
    double rho{1.0};
    double u{0.0};
    double p{1.0};
};

struct Cons1D {
    double r{1.0};
    double ru{0.0};
    double E{2.5};
};

constexpr double kGammaGas = 1.4;

inline Prim1D cons_to_prim(const Cons1D& U) {
    double rho = std::max(U.r, 1e-12);
    double u = U.ru / rho;
    double p = std::max((kGammaGas - 1.0) * (U.E - 0.5 * rho * u * u), 1e-12);
    return {rho, u, p};
}

inline Cons1D prim_to_cons(const Prim1D& W) {
    return {W.rho, W.rho * W.u, W.p / (kGammaGas - 1.0) + 0.5 * W.rho * W.u * W.u};
}

inline Cons1D euler_flux(const Prim1D& W) {
    double E = W.p / (kGammaGas - 1.0) + 0.5 * W.rho * W.u * W.u;
    return {W.rho * W.u, W.rho * W.u * W.u + W.p, W.u * (E + W.p)};
}

// Venkatakrishnan (J. Comput. Phys. 118, 120-130, 1995) smooth differentiable slope limiter
inline double venkat_slope(double wm, double wc, double wp, double dx) {
    double grad = 0.5 * (wp - wm);
    if (std::fabs(grad) < 1e-15) return 0.0;
    double w_max = std::max({wm, wc, wp});
    double w_min = std::min({wm, wc, wp});
    double eps2 = std::pow(0.25 * dx, 3);

    auto phi_v = [&](double d_max_or_min, double d_face) {
        if (std::fabs(d_face) < 1e-15) return 1.0;
        double a = d_max_or_min;
        double b = d_face;
        return (a * a + eps2 + 2.0 * b * a) / (a * a + 2.0 * b * b + a * b + eps2);
    };

    double d_right = 0.5 * grad;
    double lim_r = (d_right > 0.0) ? phi_v(w_max - wc, d_right) : phi_v(w_min - wc, d_right);
    double d_left = -0.5 * grad;
    double lim_l = (d_left > 0.0) ? phi_v(w_max - wc, d_left) : phi_v(w_min - wc, d_left);
    return std::min({1.0, lim_r, lim_l}) * grad;
}

inline Cons1D hll_flux(const Prim1D& WL, const Prim1D& WR) {
    double aL = std::sqrt(kGammaGas * WL.p / WL.rho);
    double aR = std::sqrt(kGammaGas * WR.p / WR.rho);
    double SL = std::min(WL.u - aL, WR.u - aR);
    double SR = std::max(WL.u + aL, WR.u + aR);
    Cons1D FL = euler_flux(WL);
    if (SL >= 0.0) return FL;
    Cons1D FR = euler_flux(WR);
    if (SR <= 0.0) return FR;
    Cons1D UL = prim_to_cons(WL);
    Cons1D UR = prim_to_cons(WR);
    double inv = 1.0 / (SR - SL);
    return {(SR * FL.r - SL * FR.r + SL * SR * (UR.r - UL.r)) * inv,
            (SR * FL.ru - SL * FR.ru + SL * SR * (UR.ru - UL.ru)) * inv,
            (SR * FL.E - SL * FR.E + SL * SR * (UR.E - UL.E)) * inv};
}

// Exact analytical Sod (1978) Riemann solution for (1, 0, 1) | (0.125, 0, 0.1) at x0 = 0.5
double exact_sod_density(double x, double t) {
    if (t <= 1e-12) return (x < 0.5) ? 1.0 : 0.125;
    const double x0 = 0.5;
    const double aL = std::sqrt(1.4 * 1.0 / 1.0);       // 1.1832159566
    const double p_star = 0.303130178050647;
    const double u_star = 0.927452620048950;
    const double rho_star_L = std::pow(p_star / 1.0, 1.0 / 1.4);  // 0.426319428
    const double a_star_L = std::sqrt(1.4 * p_star / rho_star_L);
    const double rho_star_R =
        0.125 * ((p_star / 0.1 + 1.0 / 6.0) / (1.0 + (1.0 / 6.0) * (p_star / 0.1)));  // 0.2655737
    const double s_head = -aL;
    const double s_tail = u_star - a_star_L;
    const double s_shock =
        std::sqrt(1.4 * 0.1 / 0.125) * std::sqrt((1.4 + 1.0) / (2.0 * 1.4) * (p_star / 0.1) +
                                                 (1.4 - 1.0) / (2.0 * 1.4));  // 1.7521557

    double xi = (x - x0) / t;
    if (xi < s_head) {
        return 1.0;
    } else if (xi < s_tail) {
        double c = (2.0 / 2.4) * (aL - 0.2 * xi);
        return std::pow(c / aL, 2.0 / 0.4);
    } else if (xi < u_star) {
        return rho_star_L;
    } else if (xi < s_shock) {
        return rho_star_R;
    } else {
        return 0.125;
    }
}

}  // namespace

SodShockResult solve_muscl_venkatakrishnan_sod(int num_cells, double t_end) {
    const int n = std::max(40, num_cells);
    const double dx = 1.0 / static_cast<double>(n);
    std::vector<Cons1D> U(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        double x = (i + 0.5) * dx;
        Prim1D W = (x < 0.5) ? Prim1D{1.0, 0.0, 1.0} : Prim1D{0.125, 0.0, 0.1};
        U[static_cast<size_t>(i)] = prim_to_cons(W);
    }

    auto compute_rhs = [&](const std::vector<Cons1D>& state, std::vector<Cons1D>& rhs) {
        std::vector<Prim1D> W(static_cast<size_t>(n));
        for (int i = 0; i < n; ++i) W[static_cast<size_t>(i)] = cons_to_prim(state[static_cast<size_t>(i)]);

        std::vector<Prim1D> dW(static_cast<size_t>(n), {0.0, 0.0, 0.0});
        for (int i = 1; i < n - 1; ++i) {
            size_t im = static_cast<size_t>(i - 1), ic = static_cast<size_t>(i),
                   ip = static_cast<size_t>(i + 1);
            dW[ic].rho = venkat_slope(W[im].rho, W[ic].rho, W[ip].rho, dx);
            dW[ic].u = venkat_slope(W[im].u, W[ic].u, W[ip].u, dx);
            dW[ic].p = venkat_slope(W[im].p, W[ic].p, W[ip].p, dx);
        }

        std::vector<Cons1D> F(static_cast<size_t>(n + 1));
        F[0] = euler_flux(W[0]);
        F[static_cast<size_t>(n)] = euler_flux(W[static_cast<size_t>(n - 1)]);
        for (int f = 1; f < n; ++f) {
            size_t il = static_cast<size_t>(f - 1), ir = static_cast<size_t>(f);
            Prim1D WL{std::max(1e-8, W[il].rho + 0.5 * dW[il].rho), W[il].u + 0.5 * dW[il].u,
                      std::max(1e-8, W[il].p + 0.5 * dW[il].p)};
            Prim1D WR{std::max(1e-8, W[ir].rho - 0.5 * dW[ir].rho), W[ir].u - 0.5 * dW[ir].u,
                      std::max(1e-8, W[ir].p - 0.5 * dW[ir].p)};
            F[static_cast<size_t>(f)] = hll_flux(WL, WR);
        }

        rhs.resize(static_cast<size_t>(n));
        for (int i = 0; i < n; ++i) {
            size_t ic = static_cast<size_t>(i);
            rhs[ic] = {-(F[ic + 1].r - F[ic].r) / dx, -(F[ic + 1].ru - F[ic].ru) / dx,
                       -(F[ic + 1].E - F[ic].E) / dx};
        }
    };

    double t = 0.0;
    std::vector<Cons1D> k1, k2, U1(static_cast<size_t>(n));
    while (t < t_end - 1e-12) {
        double max_spd = 1e-6;
        for (int i = 0; i < n; ++i) {
            Prim1D W = cons_to_prim(U[static_cast<size_t>(i)]);
            max_spd = std::max(max_spd, std::fabs(W.u) + std::sqrt(kGammaGas * W.p / W.rho));
        }
        double dt = std::min(0.42 * dx / max_spd, t_end - t);

        // SSP-RK2 (Gottlieb, Shu & Tadmor, 2001)
        compute_rhs(U, k1);
        for (int i = 0; i < n; ++i) {
            size_t ic = static_cast<size_t>(i);
            U1[ic] = {U[ic].r + dt * k1[ic].r, U[ic].ru + dt * k1[ic].ru, U[ic].E + dt * k1[ic].E};
        }
        compute_rhs(U1, k2);
        for (int i = 0; i < n; ++i) {
            size_t ic = static_cast<size_t>(i);
            U[ic] = {0.5 * (U[ic].r + U1[ic].r + dt * k2[ic].r),
                     0.5 * (U[ic].ru + U1[ic].ru + dt * k2[ic].ru),
                     0.5 * (U[ic].E + U1[ic].E + dt * k2[ic].E)};
        }
        t += dt;
    }

    SodShockResult res;
    res.num_cells = n;
    res.final_time = t_end;
    res.min_density = 1e9;
    res.max_density = -1e9;
    double l1 = 0.0;
    for (int i = 0; i < n; ++i) {
        double x = (i + 0.5) * dx;
        Prim1D W = cons_to_prim(U[static_cast<size_t>(i)]);
        double rex = exact_sod_density(x, t_end);
        l1 += std::fabs(W.rho - rex) * dx;
        res.min_density = std::min(res.min_density, W.rho);
        res.max_density = std::max(res.max_density, W.rho);
        res.profile.push_back({x, W.rho, rex, W.u, W.p});
    }
    res.density_l1_err = l1;
    return res;
}

}  // namespace anupravaha
