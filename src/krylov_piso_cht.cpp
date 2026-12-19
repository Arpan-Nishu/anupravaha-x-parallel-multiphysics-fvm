#include "anupravaha/krylov_piso_cht.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>

#include "anupravaha/gradient.hpp"

namespace anupravaha {

namespace {

constexpr double kPi = 3.14159265358979323846;

void compute_gauss_green_pressure_grad(const HybridMesh& mesh, const std::vector<double>& p,
                                       std::vector<Vec2>& grad_p) {
    const size_t nc = mesh.cells.size();
    grad_p.assign(nc, {0.0, 0.0});
    for (const auto& f : mesh.faces) {
        if (!f.is_boundary) {
            auto P = static_cast<size_t>(f.owner);
            auto N = static_cast<size_t>(f.neighbor);
            double pf = (1.0 - f.interp_lambda) * p[P] + f.interp_lambda * p[N];
            Vec2 flux = f.area_vec * pf;
            grad_p[P] += flux;
            grad_p[N] = grad_p[N] - flux;
        } else {
            // Homogeneous Neumann pressure BC (dp/dn = 0 -> p_b = p_P) on impermeable walls
            auto P = static_cast<size_t>(f.owner);
            grad_p[P] += f.area_vec * p[P];
        }
    }
    for (size_t i = 0; i < nc; ++i) {
        double inv_v = 1.0 / std::max(mesh.cells[i].volume, 1e-30);
        grad_p[i] = grad_p[i] * inv_v;
    }
}

}  // namespace

// =============================================================================
// 1. Zero-Fill Incomplete LU (`CSR_ILU0`) + Right-Preconditioned `GMRES(m)`
// =============================================================================
CSR_ILU0::CSR_ILU0(const CSRMatrix& A) { factorize(A); }

void CSR_ILU0::factorize(const CSRMatrix& A) {
    n_ = A.n;
    row_ptr_ = A.row_ptr;
    col_idx_ = A.col_idx;
    lu_vals_ = A.values;
    diag_ptr_.assign(static_cast<size_t>(n_), -1);

    for (int i = 0; i < n_; ++i) {
        int rs = row_ptr_[static_cast<size_t>(i)];
        int re = row_ptr_[static_cast<size_t>(i + 1)];
        for (int p = rs; p < re; ++p) {
            if (col_idx_[static_cast<size_t>(p)] == i) {
                diag_ptr_[static_cast<size_t>(i)] = p;
                break;
            }
        }
        if (diag_ptr_[static_cast<size_t>(i)] < 0) {
            throw std::runtime_error("CSR_ILU0 requires explicit diagonal entry in every row");
        }
    }

    // Standard IKJ zero-fill ILU(0) factorization on sorted-column CSR matrix (Saad 2003, Alg. 10.4)
    for (int i = 1; i < n_; ++i) {
        int rs_i = row_ptr_[static_cast<size_t>(i)];
        int diag_i = diag_ptr_[static_cast<size_t>(i)];
        int re_i = row_ptr_[static_cast<size_t>(i + 1)];

        for (int kp = rs_i; kp < diag_i; ++kp) {
            int k = col_idx_[static_cast<size_t>(kp)];
            int diag_k = diag_ptr_[static_cast<size_t>(k)];
            double u_kk = lu_vals_[static_cast<size_t>(diag_k)];
            if (std::fabs(u_kk) < 1e-30) u_kk = (u_kk >= 0.0 ? 1e-30 : -1e-30);
            double mult = lu_vals_[static_cast<size_t>(kp)] / u_kk;
            lu_vals_[static_cast<size_t>(kp)] = mult;

            // Two-pointer sparse row intersection for j > k in row i and row k
            int jp = kp + 1;
            int mp = diag_k + 1;
            int re_k = row_ptr_[static_cast<size_t>(k + 1)];
            while (jp < re_i && mp < re_k) {
                int cj = col_idx_[static_cast<size_t>(jp)];
                int cm = col_idx_[static_cast<size_t>(mp)];
                if (cj == cm) {
                    lu_vals_[static_cast<size_t>(jp)] -= mult * lu_vals_[static_cast<size_t>(mp)];
                    ++jp;
                    ++mp;
                } else if (cj < cm) {
                    ++jp;
                } else {
                    ++mp;
                }
            }
        }
    }
}

void CSR_ILU0::apply(const std::vector<double>& r, std::vector<double>& z) const {
    z.resize(static_cast<size_t>(n_));
    // Forward substitution: L y = r (unit lower triangular L)
    for (int i = 0; i < n_; ++i) {
        double sum = r[static_cast<size_t>(i)];
        int rs = row_ptr_[static_cast<size_t>(i)];
        int dp = diag_ptr_[static_cast<size_t>(i)];
        for (int p = rs; p < dp; ++p) {
            sum -= lu_vals_[static_cast<size_t>(p)] *
                   z[static_cast<size_t>(col_idx_[static_cast<size_t>(p)])];
        }
        z[static_cast<size_t>(i)] = sum;
    }
    // Backward substitution: U z = y
    for (int i = n_ - 1; i >= 0; --i) {
        double sum = z[static_cast<size_t>(i)];
        int dp = diag_ptr_[static_cast<size_t>(i)];
        int re = row_ptr_[static_cast<size_t>(i + 1)];
        for (int p = dp + 1; p < re; ++p) {
            sum -= lu_vals_[static_cast<size_t>(p)] *
                   z[static_cast<size_t>(col_idx_[static_cast<size_t>(p)])];
        }
        double u_ii = lu_vals_[static_cast<size_t>(dp)];
        if (std::fabs(u_ii) < 1e-30) u_ii = 1.0;
        z[static_cast<size_t>(i)] = sum / u_ii;
    }
}

GMRESStats solve_gmres(const CSRMatrix& A, const std::vector<double>& b,
                       std::vector<double>& x, int restart_m, double tol, int max_iter,
                       const CSR_ILU0* ilu0_precond, ThreadPool& pool) {
    const int n = A.n;
    const int m = std::max(2, restart_m);
    if (static_cast<int>(x.size()) != n) x.assign(static_cast<size_t>(n), 0.0);

    auto apply_precond = [&](const std::vector<double>& v_in, std::vector<double>& z_out) {
        if (ilu0_precond != nullptr) {
            ilu0_precond->apply(v_in, z_out);
        } else {
            z_out.resize(static_cast<size_t>(n));
            pool.parallel_for(n, [&](int i) {
                auto idx = static_cast<size_t>(i);
                z_out[idx] = A.inv_diag[idx] * v_in[idx];
            });
        }
    };

    double b_norm = std::sqrt(std::max(dot_parallel(b, b, pool), 1e-30));
    std::vector<double> r(static_cast<size_t>(n)), w(static_cast<size_t>(n));
    A.spmv(x, w, pool);
    pool.parallel_for(n, [&](int i) {
        auto idx = static_cast<size_t>(i);
        r[idx] = b[idx] - w[idx];
    });
    double beta = std::sqrt(dot_parallel(r, r, pool));

    GMRESStats stats;
    stats.initial_residual = beta / b_norm;
    stats.final_residual = stats.initial_residual;
    stats.residual_history.push_back(stats.initial_residual);
    if (stats.final_residual <= tol) {
        stats.converged = true;
        return stats;
    }

    std::vector<std::vector<double>> V(static_cast<size_t>(m + 1),
                                       std::vector<double>(static_cast<size_t>(n), 0.0));
    std::vector<std::vector<double>> Z(static_cast<size_t>(m),
                                       std::vector<double>(static_cast<size_t>(n), 0.0));
    std::vector<std::vector<double>> H(static_cast<size_t>(m + 1),
                                       std::vector<double>(static_cast<size_t>(m), 0.0));
    std::vector<double> cs(static_cast<size_t>(m), 0.0);
    std::vector<double> sn(static_cast<size_t>(m), 0.0);
    std::vector<double> g(static_cast<size_t>(m + 1), 0.0);

    int total_iters = 0;
    while (total_iters < max_iter) {
        A.spmv(x, w, pool);
        pool.parallel_for(n, [&](int i) {
            auto idx = static_cast<size_t>(i);
            r[idx] = b[idx] - w[idx];
        });
        beta = std::sqrt(dot_parallel(r, r, pool));
        stats.final_residual = beta / b_norm;
        if (stats.final_residual <= tol) {
            stats.converged = true;
            break;
        }

        double inv_beta = 1.0 / std::max(beta, 1e-30);
        pool.parallel_for(n, [&](int i) {
            auto idx = static_cast<size_t>(i);
            V[0][idx] = r[idx] * inv_beta;
        });
        std::fill(g.begin(), g.end(), 0.0);
        g[0] = beta;

        int k_used = 0;
        for (int j = 0; j < m && total_iters < max_iter; ++j) {
            apply_precond(V[static_cast<size_t>(j)], Z[static_cast<size_t>(j)]);
            A.spmv(Z[static_cast<size_t>(j)], w, pool);

            // Modified Gram-Schmidt orthogonalization
            for (int i = 0; i <= j; ++i) {
                double hij = dot_parallel(w, V[static_cast<size_t>(i)], pool);
                H[static_cast<size_t>(i)][static_cast<size_t>(j)] = hij;
                pool.parallel_for(n, [&](int row) {
                    auto r_idx = static_cast<size_t>(row);
                    w[r_idx] -= hij * V[static_cast<size_t>(i)][r_idx];
                });
            }
            double h_next = std::sqrt(dot_parallel(w, w, pool));
            H[static_cast<size_t>(j + 1)][static_cast<size_t>(j)] = h_next;
            if (h_next > 1e-30) {
                double inv_h = 1.0 / h_next;
                pool.parallel_for(n, [&](int row) {
                    auto r_idx = static_cast<size_t>(row);
                    V[static_cast<size_t>(j + 1)][r_idx] = w[r_idx] * inv_h;
                });
            }

            // Apply previous Givens rotations to column j of H
            for (int i = 0; i < j; ++i) {
                auto ii = static_cast<size_t>(i);
                auto jj = static_cast<size_t>(j);
                double temp = cs[ii] * H[ii][jj] + sn[ii] * H[ii + 1][jj];
                H[ii + 1][jj] = -sn[ii] * H[ii][jj] + cs[ii] * H[ii + 1][jj];
                H[ii][jj] = temp;
            }

            // Compute new Givens rotation j
            auto jj = static_cast<size_t>(j);
            double h_jj = H[jj][jj];
            double h_j1 = H[jj + 1][jj];
            double denom = std::hypot(h_jj, h_j1);
            cs[jj] = (denom > 1e-30) ? (h_jj / denom) : 1.0;
            sn[jj] = (denom > 1e-30) ? (h_j1 / denom) : 0.0;
            H[jj][jj] = cs[jj] * h_jj + sn[jj] * h_j1;
            H[jj + 1][jj] = 0.0;

            double g_j = g[jj];
            g[jj] = cs[jj] * g_j;
            g[jj + 1] = -sn[jj] * g_j;

            ++total_iters;
            k_used = j + 1;
            stats.iterations = total_iters;
            stats.final_residual = std::fabs(g[jj + 1]) / b_norm;
            stats.residual_history.push_back(stats.final_residual);
            if (stats.final_residual <= tol) {
                stats.converged = true;
                break;
            }
        }

        // Solve k_used x k_used upper-triangular system H y = g and update x += sum_j y_j Z_j
        std::vector<double> y(static_cast<size_t>(k_used), 0.0);
        for (int i = k_used - 1; i >= 0; --i) {
            auto ii = static_cast<size_t>(i);
            double s = g[ii];
            for (int col = i + 1; col < k_used; ++col) {
                s -= H[ii][static_cast<size_t>(col)] * y[static_cast<size_t>(col)];
            }
            double d = H[ii][ii];
            y[ii] = (std::fabs(d) > 1e-30) ? (s / d) : 0.0;
        }
        for (int j = 0; j < k_used; ++j) {
            double yj = y[static_cast<size_t>(j)];
            pool.parallel_for(n, [&](int row) {
                auto r_idx = static_cast<size_t>(row);
                x[r_idx] += yj * Z[static_cast<size_t>(j)][r_idx];
            });
        }

        if (stats.converged) break;
        ++stats.restarts;
    }
    return stats;
}

// =============================================================================
// 2. Time-Accurate Unsteady 2-Stage `PISO` Navier-Stokes Solver (Issa, JCP 1986)
// =============================================================================
UnsteadyPISOResult solve_unsteady_piso_taylor_green(const HybridMesh& mesh, double nu,
                                                    double dt, int num_steps,
                                                    ThreadPool& pool,
                                                    const std::string& vtk_out) {
    const int nc = static_cast<int>(mesh.cells.size());
    const int nf = static_cast<int>(mesh.faces.size());
    WLSQGradient wlsq(mesh);

    auto u_exact_fn = [&](const Vec2& pt, double t) -> Vec2 {
        double dec = std::exp(-2.0 * kPi * kPi * nu * t);
        return {std::sin(kPi * pt.x) * std::cos(kPi * pt.y) * dec,
                -std::cos(kPi * pt.x) * std::sin(kPi * pt.y) * dec};
    };
    auto p_exact_fn = [&](const Vec2& pt, double t) -> double {
        double dec2 = std::exp(-4.0 * kPi * kPi * nu * t);
        return 0.25 * (std::cos(2.0 * kPi * pt.x) + std::cos(2.0 * kPi * pt.y)) * dec2;
    };

    std::vector<double> ux(static_cast<size_t>(nc), 0.0);
    std::vector<double> uy(static_cast<size_t>(nc), 0.0);
    std::vector<double> p(static_cast<size_t>(nc), 0.0);
    std::vector<double> mdot(static_cast<size_t>(nf), 0.0);

    for (int i = 0; i < nc; ++i) {
        auto idx = static_cast<size_t>(i);
        Vec2 u0 = u_exact_fn(mesh.cells[idx].centroid, 0.0);
        ux[idx] = u0.x;
        uy[idx] = u0.y;
        p[idx] = p_exact_fn(mesh.cells[idx].centroid, 0.0);
    }
    for (int fid = 0; fid < nf; ++fid) {
        auto fk = static_cast<size_t>(fid);
        const auto& f = mesh.faces[fk];
        if (!f.is_boundary) {
            Vec2 uf = u_exact_fn(f.centroid, 0.0);
            mdot[fk] = dot(uf, f.area_vec);
        }
    }

    auto compute_ke = [&](const std::vector<double>& vx, const std::vector<double>& vy) {
        double ke = 0.0;
        for (int i = 0; i < nc; ++i) {
            auto idx = static_cast<size_t>(i);
            ke += 0.5 * mesh.cells[idx].volume * (vx[idx] * vx[idx] + vy[idx] * vy[idx]);
        }
        return ke;
    };

    UnsteadyPISOResult res;
    res.num_cells = nc;
    res.num_steps = num_steps;
    res.ke_initial = compute_ke(ux, uy);
    res.time_history.push_back(0.0);
    res.ke_sim_history.push_back(res.ke_initial);
    res.ke_exact_history.push_back(0.25);

    std::vector<Vec2> gux(static_cast<size_t>(nc)), guy(static_cast<size_t>(nc)),
        gp(static_cast<size_t>(nc)), gpp(static_cast<size_t>(nc));
    double max_div_all = 0.0;

    for (int step = 1; step <= num_steps; ++step) {
        wlsq.compute(ux, gux, pool);
        wlsq.compute(uy, guy, pool);
        compute_gauss_green_pressure_grad(mesh, p, gp);

        // 1. Assemble Unsteady Backward-Euler Momentum Predictor (separate u/v free-slip walls)
        CSRBuilder bld_u(nc), bld_v(nc);
        std::vector<double> a_diag_u(static_cast<size_t>(nc), 0.0);
        std::vector<double> a_diag_v(static_cast<size_t>(nc), 0.0);
        std::vector<double> rhs_u(static_cast<size_t>(nc), 0.0);
        std::vector<double> rhs_v(static_cast<size_t>(nc), 0.0);

        // Store interior neighbor coefficients for PISO Stage-2 explicit neighbor split
        std::vector<double> face_aN_P(static_cast<size_t>(nf), 0.0);
        std::vector<double> face_aP_N(static_cast<size_t>(nf), 0.0);

        for (int i = 0; i < nc; ++i) {
            auto idx = static_cast<size_t>(i);
            double vol = mesh.cells[idx].volume;
            double a_time = vol / dt;
            a_diag_u[idx] += a_time;
            a_diag_v[idx] += a_time;
            rhs_u[idx] = a_time * ux[idx] - vol * gp[idx].x;
            rhs_v[idx] = a_time * uy[idx] - vol * gp[idx].y;
        }

        for (int fid = 0; fid < nf; ++fid) {
            auto fk = static_cast<size_t>(fid);
            const auto& f = mesh.faces[fk];
            double df = nu * f.E_mag / std::max(f.dist_PN, 1e-12);
            if (!f.is_boundary) {
                int P = f.owner, N = f.neighbor;
                double mf = mdot[fk];
                double fp = std::max(mf, 0.0), fn = std::max(-mf, 0.0);
                double dP = df + fp;
                double dN = df + fn;
                double c_PN = -(df + fn);
                double c_NP = -(df + fp);

                a_diag_u[static_cast<size_t>(P)] += dP;
                a_diag_u[static_cast<size_t>(N)] += dN;
                a_diag_v[static_cast<size_t>(P)] += dP;
                a_diag_v[static_cast<size_t>(N)] += dN;
                bld_u.add(P, N, c_PN);
                bld_u.add(N, P, c_NP);
                bld_v.add(P, N, c_PN);
                bld_v.add(N, P, c_NP);
                face_aN_P[fk] = c_PN;
                face_aP_N[fk] = c_NP;

                double lam = f.interp_lambda;
                Vec2 gu_f = gux[static_cast<size_t>(P)] * (1.0 - lam) + gux[static_cast<size_t>(N)] * lam;
                Vec2 gv_f = guy[static_cast<size_t>(P)] * (1.0 - lam) + guy[static_cast<size_t>(N)] * lam;
                double u_up = (mf >= 0.0) ? ux[static_cast<size_t>(P)] : ux[static_cast<size_t>(N)];
                double v_up = (mf >= 0.0) ? uy[static_cast<size_t>(P)] : uy[static_cast<size_t>(N)];
                double u_hi = (1.0 - lam) * ux[static_cast<size_t>(P)] + lam * ux[static_cast<size_t>(N)] +
                              dot(gu_f, f.skew_vec);
                double v_hi = (1.0 - lam) * uy[static_cast<size_t>(P)] + lam * uy[static_cast<size_t>(N)] +
                              dot(gv_f, f.skew_vec);

                double su_c = -mf * (u_hi - u_up) + nu * dot(gu_f, f.T_vec);
                double sv_c = -mf * (v_hi - v_up) + nu * dot(gv_f, f.T_vec);
                rhs_u[static_cast<size_t>(P)] += su_c;
                rhs_u[static_cast<size_t>(N)] -= su_c;
                rhs_v[static_cast<size_t>(P)] += sv_c;
                rhs_v[static_cast<size_t>(N)] -= sv_c;
            } else {
                int P = f.owner;
                // Impermeable free-slip box walls:
                // Left/Right: u = 0 (Dirichlet), dv/dn = 0 (Neumann zero shear)
                // Bottom/Top: du/dn = 0 (Neumann zero shear), v = 0 (Dirichlet)
                if (f.bc_tag == BCTag::Left || f.bc_tag == BCTag::Right) {
                    a_diag_u[static_cast<size_t>(P)] += df;
                    rhs_u[static_cast<size_t>(P)] += nu * dot(gux[static_cast<size_t>(P)], f.T_vec);
                } else if (f.bc_tag == BCTag::Bottom || f.bc_tag == BCTag::Top) {
                    a_diag_v[static_cast<size_t>(P)] += df;
                    rhs_v[static_cast<size_t>(P)] += nu * dot(guy[static_cast<size_t>(P)], f.T_vec);
                }
            }
        }

        std::vector<double> r_u(static_cast<size_t>(nc)), r_v(static_cast<size_t>(nc));
        for (int i = 0; i < nc; ++i) {
            auto idx = static_cast<size_t>(i);
            bld_u.add(i, i, a_diag_u[idx]);
            bld_v.add(i, i, a_diag_v[idx]);
            r_u[idx] = mesh.cells[idx].volume / a_diag_u[idx];
            r_v[idx] = mesh.cells[idx].volume / a_diag_v[idx];
        }
        CSRMatrix A_u = bld_u.finalize();
        CSRMatrix A_v = bld_v.finalize();
        CSR_ILU0 ilu_u(A_u), ilu_v(A_v);

        std::vector<double> ux_s = ux, uy_s = uy;
        solve_gmres(A_u, rhs_u, ux_s, 20, 1e-10, 120, &ilu_u, pool);
        solve_gmres(A_v, rhs_v, uy_s, 20, 1e-10, 120, &ilu_v, pool);

        // Assemble SPD Pressure-Correction Matrix (shared across PISO Stage 1 & Stage 2)
        CSRBuilder pp_bld(nc);
        pp_bld.set_pinned_row(0, 1.0);
        std::vector<double> df_face(static_cast<size_t>(nf), 0.0);
        std::vector<double> mdot_s1(static_cast<size_t>(nf), 0.0);
        std::vector<double> pp_rhs1(static_cast<size_t>(nc), 0.0);

        for (int fid = 0; fid < nf; ++fid) {
            auto fk = static_cast<size_t>(fid);
            const auto& f = mesh.faces[fk];
            if (f.is_boundary) continue;
            int P = f.owner, N = f.neighbor;
            double lam = f.interp_lambda;
            double r_avg = 0.5 * ((1.0 - lam) * (r_u[static_cast<size_t>(P)] + r_v[static_cast<size_t>(P)]) +
                                  lam * (r_u[static_cast<size_t>(N)] + r_v[static_cast<size_t>(N)]));
            double df_p = r_avg * (f.E_mag / std::max(f.dist_PN, 1e-12));
            df_face[fk] = df_p;

            Vec2 u_bar{(1.0 - lam) * ux_s[static_cast<size_t>(P)] + lam * ux_s[static_cast<size_t>(N)],
                       (1.0 - lam) * uy_s[static_cast<size_t>(P)] + lam * uy_s[static_cast<size_t>(N)]};
            Vec2 u_old_bar{(1.0 - lam) * ux[static_cast<size_t>(P)] + lam * ux[static_cast<size_t>(N)],
                           (1.0 - lam) * uy[static_cast<size_t>(P)] + lam * uy[static_cast<size_t>(N)]};
            Vec2 gp_bar = gp[static_cast<size_t>(P)] * (1.0 - lam) + gp[static_cast<size_t>(N)] * lam;

            // Unsteady Rhie-Chow consistent time-step term (Choi & Moin / Jasak)
            double dt_rc = (r_avg / dt) * (mdot[fk] - dot(u_old_bar, f.area_vec));
            double mf1 = dot(u_bar, f.area_vec) -
                         df_p * ((p[static_cast<size_t>(N)] - p[static_cast<size_t>(P)]) -
                                 dot(gp_bar, f.d_PN)) +
                         dt_rc;
            mdot_s1[fk] = mf1;
            if (P != 0) pp_rhs1[static_cast<size_t>(P)] -= mf1;
            if (N != 0) pp_rhs1[static_cast<size_t>(N)] += mf1;

            if (P != 0 && N != 0) {
                pp_bld.add(P, P, df_p);
                pp_bld.add(N, N, df_p);
                pp_bld.add(P, N, -df_p);
                pp_bld.add(N, P, -df_p);
            } else if (P == 0 && N != 0) {
                pp_bld.add(N, N, df_p);
            } else if (N == 0 && P != 0) {
                pp_bld.add(P, P, df_p);
            }
        }
        CSRMatrix A_pp = pp_bld.finalize();

        // PISO Corrector Stage 1
        std::vector<double> pp1(static_cast<size_t>(nc), 0.0);
        solve_pcg(A_pp, pp_rhs1, pp1, 1e-11, 500, pool);
        compute_gauss_green_pressure_grad(mesh, pp1, gpp);

        std::vector<double> ux_ss(static_cast<size_t>(nc)), uy_ss(static_cast<size_t>(nc));
        for (int i = 0; i < nc; ++i) {
            auto idx = static_cast<size_t>(i);
            ux_ss[idx] = ux_s[idx] - r_u[idx] * gpp[idx].x;
            uy_ss[idx] = uy_s[idx] - r_v[idx] * gpp[idx].y;
            p[idx] += pp1[idx];
        }

        // PISO Corrector Stage 2: Explicit Neighbor-Velocity Correction (Issa 1986, Eq. 20)
        std::vector<double> sum_an_dux(static_cast<size_t>(nc), 0.0);
        std::vector<double> sum_an_duy(static_cast<size_t>(nc), 0.0);
        for (int fid = 0; fid < nf; ++fid) {
            auto fk = static_cast<size_t>(fid);
            const auto& f = mesh.faces[fk];
            if (f.is_boundary) continue;
            auto P = static_cast<size_t>(f.owner);
            auto N = static_cast<size_t>(f.neighbor);
            sum_an_dux[P] += face_aN_P[fk] * (ux_ss[N] - ux_s[N]);
            sum_an_duy[P] += face_aN_P[fk] * (uy_ss[N] - uy_s[N]);
            sum_an_dux[N] += face_aP_N[fk] * (ux_ss[P] - ux_s[P]);
            sum_an_duy[N] += face_aP_N[fk] * (uy_ss[P] - uy_s[P]);
        }

        std::vector<double> ux_sss(static_cast<size_t>(nc)), uy_sss(static_cast<size_t>(nc));
        for (int i = 0; i < nc; ++i) {
            auto idx = static_cast<size_t>(i);
            ux_sss[idx] = ux_ss[idx] - sum_an_dux[idx] / a_diag_u[idx];
            uy_sss[idx] = uy_ss[idx] - sum_an_duy[idx] / a_diag_v[idx];
        }

        compute_gauss_green_pressure_grad(mesh, p, gp);
        std::vector<double> mdot_s2(static_cast<size_t>(nf), 0.0);
        std::vector<double> pp_rhs2(static_cast<size_t>(nc), 0.0);
        for (int fid = 0; fid < nf; ++fid) {
            auto fk = static_cast<size_t>(fid);
            const auto& f = mesh.faces[fk];
            if (f.is_boundary) continue;
            int P = f.owner, N = f.neighbor;
            double lam = f.interp_lambda;
            double df_p = df_face[fk];
            Vec2 u_bar{(1.0 - lam) * ux_sss[static_cast<size_t>(P)] + lam * ux_sss[static_cast<size_t>(N)],
                       (1.0 - lam) * uy_sss[static_cast<size_t>(P)] + lam * uy_sss[static_cast<size_t>(N)]};
            Vec2 gp_bar = gp[static_cast<size_t>(P)] * (1.0 - lam) + gp[static_cast<size_t>(N)] * lam;
            double mf2 = dot(u_bar, f.area_vec) -
                         df_p * ((p[static_cast<size_t>(N)] - p[static_cast<size_t>(P)]) -
                                 dot(gp_bar, f.d_PN));
            mdot_s2[fk] = mf2;
            if (P != 0) pp_rhs2[static_cast<size_t>(P)] -= mf2;
            if (N != 0) pp_rhs2[static_cast<size_t>(N)] += mf2;
        }

        std::vector<double> pp2(static_cast<size_t>(nc), 0.0);
        solve_pcg(A_pp, pp_rhs2, pp2, 1e-11, 500, pool);
        compute_gauss_green_pressure_grad(mesh, pp2, gpp);

        for (int fid = 0; fid < nf; ++fid) {
            auto fk = static_cast<size_t>(fid);
            const auto& f = mesh.faces[fk];
            if (f.is_boundary) {
                mdot[fk] = 0.0;
            } else {
                mdot[fk] = mdot_s2[fk] - df_face[fk] * (pp2[static_cast<size_t>(f.neighbor)] -
                                                        pp2[static_cast<size_t>(f.owner)]);
            }
        }

        double p_mean = 0.0, v_tot = 0.0;
        for (int i = 0; i < nc; ++i) {
            auto idx = static_cast<size_t>(i);
            ux[idx] = ux_sss[idx] - r_u[idx] * gpp[idx].x;
            uy[idx] = uy_sss[idx] - r_v[idx] * gpp[idx].y;
            p[idx] += pp2[idx];
            p_mean += p[idx] * mesh.cells[idx].volume;
            v_tot += mesh.cells[idx].volume;
        }
        p_mean /= std::max(v_tot, 1e-30);
        for (double& pv : p) pv -= p_mean;

        std::vector<double> cdiv(static_cast<size_t>(nc), 0.0);
        for (int fid = 0; fid < nf; ++fid) {
            auto fk = static_cast<size_t>(fid);
            const auto& f = mesh.faces[fk];
            if (!f.is_boundary) {
                cdiv[static_cast<size_t>(f.owner)] += mdot[fk];
                cdiv[static_cast<size_t>(f.neighbor)] -= mdot[fk];
            }
        }
        for (double cd : cdiv) max_div_all = std::max(max_div_all, std::fabs(cd));

        double t_now = step * dt;
        double ke_now = compute_ke(ux, uy);
        double ke_ex = 0.25 * std::exp(-4.0 * kPi * kPi * nu * t_now);
        res.time_history.push_back(t_now);
        res.ke_sim_history.push_back(ke_now);
        res.ke_exact_history.push_back(ke_ex);
    }

    res.final_time = num_steps * dt;
    res.ke_final_sim = res.ke_sim_history.back();
    res.ke_final_exact = res.ke_exact_history.back();
    res.ke_rel_error = std::fabs(res.ke_final_sim - res.ke_final_exact) /
                       std::max(res.ke_final_exact, 1e-30);
    res.max_mass_divergence = max_div_all;

    double err2 = 0.0, ref2 = 0.0;
    std::vector<Vec2> u_vec(static_cast<size_t>(nc));
    for (int i = 0; i < nc; ++i) {
        auto idx = static_cast<size_t>(i);
        u_vec[idx] = {ux[idx], uy[idx]};
        Vec2 ue = u_exact_fn(mesh.cells[idx].centroid, res.final_time);
        double v_c = mesh.cells[idx].volume;
        err2 += v_c * norm2(u_vec[idx] - ue);
        ref2 += v_c * norm2(ue);
    }
    res.velocity_l2_error = std::sqrt(err2 / std::max(ref2, 1e-30));

    if (!vtk_out.empty()) {
        mesh.write_vtk(vtk_out, {{"pressure", p}}, {{"velocity", u_vec}});
    }
    return res;
}

// =============================================================================
// 3. Monolithic Unstructured Conjugate Heat Transfer (`CHT`) Solid-Fluid FVM
// =============================================================================
CHTResult solve_conjugate_heat_transfer_fvm(const HybridMesh& mesh, double k_solid,
                                            double k_fluid, double u_max_coolant,
                                            ThreadPool& pool,
                                            const std::string& vtk_out) {
    const int nc = static_cast<int>(mesh.cells.size());
    const int nf = static_cast<int>(mesh.faces.size());
    constexpr double y_int = 0.50;
    constexpr double t_hot = 400.0;
    constexpr double t_cold = 300.0;

    std::vector<bool> is_solid(static_cast<size_t>(nc), false);
    std::vector<double> k_cell(static_cast<size_t>(nc), k_fluid);
    std::vector<Vec2> u_cell(static_cast<size_t>(nc), {0.0, 0.0});
    int n_solid = 0, n_fluid = 0;

    for (int i = 0; i < nc; ++i) {
        auto idx = static_cast<size_t>(i);
        if (mesh.cells[idx].centroid.y < y_int) {
            is_solid[idx] = true;
            k_cell[idx] = k_solid;
            ++n_solid;
        } else {
            is_solid[idx] = false;
            k_cell[idx] = k_fluid;
            double y = mesh.cells[idx].centroid.y;
            double ux = 4.0 * u_max_coolant * (y - y_int) * (1.0 - y) / 0.25;
            u_cell[idx] = {std::max(0.0, ux), 0.0};
            ++n_fluid;
        }
    }

    auto face_velocity = [&](const Face& f) -> Vec2 {
        if (f.centroid.y < y_int - 1e-8) return {0.0, 0.0};
        if (!f.is_boundary && (is_solid[static_cast<size_t>(f.owner)] !=
                               is_solid[static_cast<size_t>(f.neighbor)])) {
            return {0.0, 0.0};  // No-slip solid-fluid interface at y = 0.5
        }
        double y = f.centroid.y;
        double ux = 4.0 * u_max_coolant * std::max(0.0, (y - y_int) * (1.0 - y)) / 0.25;
        return {ux, 0.0};
    };

    // Harmonic interface conductance: G_f = (E_mag / dist_PN) * (dP + dN) / (dP/kP + dN/kN)
    std::vector<double> g_harm(static_cast<size_t>(nf), 0.0);
    std::vector<double> mdot_f(static_cast<size_t>(nf), 0.0);

    CSRBuilder bld(nc);
    std::vector<double> rhs(static_cast<size_t>(nc), 0.0);

    for (int fid = 0; fid < nf; ++fid) {
        auto fk = static_cast<size_t>(fid);
        const auto& f = mesh.faces[fk];
        Vec2 uf = face_velocity(f);
        double mf = dot(uf, f.area_vec);
        mdot_f[fk] = mf;

        if (!f.is_boundary) {
            int P = f.owner, N = f.neighbor;
            double kP = k_cell[static_cast<size_t>(P)];
            double kN = k_cell[static_cast<size_t>(N)];
            double dP = std::max(std::fabs(dot(f.centroid - mesh.cells[static_cast<size_t>(P)].centroid,
                                               f.normal)),
                                 1e-12);
            double dN = std::max(std::fabs(dot(mesh.cells[static_cast<size_t>(N)].centroid - f.centroid,
                                               f.normal)),
                                 1e-12);
            double k_eff = (dP + dN) / (dP / kP + dN / kN);
            double gf = k_eff * (f.E_mag / std::max(f.dist_PN, 1e-12));
            g_harm[fk] = gf;

            double fp = std::max(mf, 0.0), fn = std::max(-mf, 0.0);
            bld.add(P, P, gf + fp);
            bld.add(P, N, -(gf + fn));
            bld.add(N, N, gf + fn);
            bld.add(N, P, -(gf + fp));
        } else {
            int P = f.owner;
            double kP = k_cell[static_cast<size_t>(P)];
            double gb = kP * (f.E_mag / std::max(f.dist_PN, 1e-12));
            g_harm[fk] = gb;

            if (f.bc_tag == BCTag::Bottom) {
                bld.add(P, P, gb);
                rhs[static_cast<size_t>(P)] += gb * t_hot;
            } else if (f.bc_tag == BCTag::Top) {
                bld.add(P, P, gb);
                rhs[static_cast<size_t>(P)] += gb * t_cold;
            } else if (f.bc_tag == BCTag::Left && !is_solid[static_cast<size_t>(P)] &&
                       u_max_coolant > 0.0) {
                // Coolant inlet at T_in = 300 K (mf < 0 since outward normal on Left is (-1, 0))
                double fn = std::max(-mf, 0.0);
                bld.add(P, P, gb + std::max(mf, 0.0));
                rhs[static_cast<size_t>(P)] += (gb + fn) * t_cold;
            } else if (f.bc_tag == BCTag::Right && !is_solid[static_cast<size_t>(P)] &&
                       u_max_coolant > 0.0) {
                // Convective zero-gradient outflow (dT/dx = 0; outward enthalpy flux = mf * T_P)
                bld.add(P, P, std::max(mf, 0.0));
            }
            // All remaining solid side walls (and stagnant fluid side walls) are adiabatic (zero flux)
        }
    }

    CSRMatrix A = bld.finalize();
    CSR_ILU0 ilu(A);
    std::vector<double> T(static_cast<size_t>(nc), 0.5 * (t_hot + t_cold));
    solve_gmres(A, rhs, T, 30, 1e-12, 300, &ilu, pool);

    // Evaluate exact interface temperature & global solid/fluid energy conservation
    double t_int_area_sum = 0.0, int_area = 0.0;
    double q_bot = 0.0, q_int_s2f = 0.0, q_fluid_sink = 0.0;

    for (int fid = 0; fid < nf; ++fid) {
        auto fk = static_cast<size_t>(fid);
        const auto& f = mesh.faces[fk];
        if (!f.is_boundary) {
            auto P = static_cast<size_t>(f.owner);
            auto N = static_cast<size_t>(f.neighbor);
            if (is_solid[P] != is_solid[N]) {
                size_t s_id = is_solid[P] ? P : N;
                size_t f_id = is_solid[P] ? N : P;
                double d_s = std::max(std::fabs(dot(f.centroid - mesh.cells[s_id].centroid, f.normal)),
                                      1e-12);
                double d_f = std::max(std::fabs(dot(mesh.cells[f_id].centroid - f.centroid, f.normal)),
                                      1e-12);
                double w_s = k_solid / d_s;
                double w_f = k_fluid / d_f;
                double t_if = (w_s * T[s_id] + w_f * T[f_id]) / (w_s + w_f);
                t_int_area_sum += t_if * f.area;
                int_area += f.area;
                q_int_s2f += g_harm[fk] * (T[s_id] - T[f_id]);
            }
        } else {
            auto P = static_cast<size_t>(f.owner);
            double gb = g_harm[fk];
            double mf = mdot_f[fk];
            if (f.bc_tag == BCTag::Bottom) {
                q_bot += gb * (t_hot - T[P]);
            } else if (f.bc_tag == BCTag::Top) {
                q_fluid_sink += gb * (T[P] - t_cold);
            } else if (f.bc_tag == BCTag::Left && !is_solid[P] && u_max_coolant > 0.0) {
                double fn = std::max(-mf, 0.0);
                // Heat leaving fluid through Left boundary (minus heat entering)
                q_fluid_sink += gb * (T[P] - t_cold) - fn * t_cold + std::max(mf, 0.0) * T[P];
            } else if (f.bc_tag == BCTag::Right && !is_solid[P] && u_max_coolant > 0.0) {
                q_fluid_sink += std::max(mf, 0.0) * T[P];
            }
        }
    }

    CHTResult out;
    out.num_cells = nc;
    out.solid_cells = n_solid;
    out.fluid_cells = n_fluid;
    out.interface_temp_mean = t_int_area_sum / std::max(int_area, 1e-30);
    double q_1d = (t_hot - t_cold) / (y_int / k_solid + (1.0 - y_int) / k_fluid);
    out.interface_temp_exact_1d = t_hot - (y_int / k_solid) * q_1d;
    out.q_bottom_hot = q_bot;
    out.q_interface_s2f = q_int_s2f;
    out.q_top_cold_plus_outflow = q_fluid_sink;
    out.flux_conservation_rel_err =
        std::max(std::fabs(q_bot - q_int_s2f), std::fabs(q_int_s2f - q_fluid_sink)) /
        std::max(std::fabs(q_bot), 1e-30);
    out.temperature = T;

    if (!vtk_out.empty()) {
        mesh.write_vtk(vtk_out, {{"temperature_K", T}, {"conductivity", k_cell}},
                       {{"coolant_velocity", u_cell}});
    }
    return out;
}

// =============================================================================
// 4. Native 3D Gmsh `.msh` v2.2 ASCII CAD Importer & Exporter (Wedge + Hex)
// =============================================================================
void export_gmsh_3d_msh2(const HybridMesh3D& mesh, const std::string& filepath) {
    std::ofstream out(filepath);
    if (!out) {
        throw std::runtime_error("Cannot open 3D Gmsh .msh output path: " + filepath);
    }
    out << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n";
    out << "$Nodes\n" << mesh.vertices.size() << "\n";
    out << std::setprecision(15);
    for (size_t i = 0; i < mesh.vertices.size(); ++i) {
        out << (i + 1) << " " << mesh.vertices[i].x << " " << mesh.vertices[i].y << " "
            << mesh.vertices[i].z << "\n";
    }
    out << "$EndNodes\n";
    out << "$Elements\n" << mesh.cells.size() << "\n";
    for (size_t cid = 0; cid < mesh.cells.size(); ++cid) {
        const auto& c = mesh.cells[cid];
        // Gmsh v2.2 element types: 5 = 8-node Hexahedron, 6 = 6-node Prism/Wedge
        int elm_type = (c.vtk_type == 13) ? 6 : 5;
        out << (cid + 1) << " " << elm_type << " 2 1 1";
        for (int v : c.vertices) out << " " << (v + 1);
        out << "\n";
    }
    out << "$EndElements\n";
}

HybridMesh3D import_gmsh_3d_msh2(const std::string& filepath) {
    std::ifstream in(filepath);
    if (!in) {
        throw std::runtime_error("Cannot open 3D Gmsh .msh file: " + filepath);
    }
    HybridMesh3D mesh;
    std::string line;
    double min_x = 1e30, max_x = -1e30, min_y = 1e30, max_y = -1e30, min_z = 1e30, max_z = -1e30;

    while (std::getline(in, line)) {
        if (line.rfind("$Nodes", 0) == 0) {
            size_t n_nodes = 0;
            in >> n_nodes;
            mesh.vertices.resize(n_nodes);
            for (size_t i = 0; i < n_nodes; ++i) {
                size_t id1 = 0;
                double x = 0.0, y = 0.0, z = 0.0;
                in >> id1 >> x >> y >> z;
                if (id1 >= 1 && id1 <= n_nodes) {
                    mesh.vertices[id1 - 1] = {x, y, z};
                }
                min_x = std::min(min_x, x);
                max_x = std::max(max_x, x);
                min_y = std::min(min_y, y);
                max_y = std::max(max_y, y);
                min_z = std::min(min_z, z);
                max_z = std::max(max_z, z);
            }
        } else if (line.rfind("$Elements", 0) == 0) {
            size_t n_elms = 0;
            in >> n_elms;
            std::getline(in, line);
            for (size_t e = 0; e < n_elms; ++e) {
                std::getline(in, line);
                if (line.empty()) continue;
                std::istringstream iss(line);
                int eid = 0, etype = 0, ntags = 0;
                iss >> eid >> etype >> ntags;
                for (int t = 0; t < ntags; ++t) {
                    int dummy = 0;
                    iss >> dummy;
                }
                if (etype == 6) {
                    // 6-node triangular prism (VTK_WEDGE = 13)
                    int v0, v1, v2, v3, v4, v5;
                    iss >> v0 >> v1 >> v2 >> v3 >> v4 >> v5;
                    --v0; --v1; --v2; --v3; --v4; --v5;
                    Cell3D w;
                    w.vtk_type = 13;
                    w.vertices = {v0, v1, v2, v3, v4, v5};
                    w.local_faces = {{v0, v1, v2},
                                     {v3, v4, v5},
                                     {v0, v1, v4, v3},
                                     {v1, v2, v5, v4},
                                     {v2, v0, v3, v5}};
                    mesh.cells.push_back(std::move(w));
                } else if (etype == 5) {
                    // 8-node hexahedron (VTK_HEXAHEDRON = 12)
                    int v0, v1, v2, v3, v4, v5, v6, v7;
                    iss >> v0 >> v1 >> v2 >> v3 >> v4 >> v5 >> v6 >> v7;
                    --v0; --v1; --v2; --v3; --v4; --v5; --v6; --v7;
                    Cell3D h;
                    h.vtk_type = 12;
                    h.vertices = {v0, v1, v2, v3, v4, v5, v6, v7};
                    h.local_faces = {{v0, v1, v2, v3}, {v4, v5, v6, v7},
                                     {v0, v1, v5, v4}, {v1, v2, v6, v5},
                                     {v2, v3, v7, v6}, {v3, v0, v4, v7}};
                    mesh.cells.push_back(std::move(h));
                }
            }
        }
    }
    mesh.lx = std::max(max_x - min_x, 1e-12);
    mesh.ly = std::max(max_y - min_y, 1e-12);
    mesh.lz = std::max(max_z - min_z, 1e-12);
    mesh.finalize_3d_topology_and_wlsq();
    return mesh;
}

}  // namespace anupravaha
