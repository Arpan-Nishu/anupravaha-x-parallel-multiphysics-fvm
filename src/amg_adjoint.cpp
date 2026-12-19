#include "anupravaha/amg_adjoint.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#if defined(__aarch64__) || defined(_M_ARM64)
#include <arm_neon.h>
#endif

#include "anupravaha/mit_frontier.hpp"

namespace anupravaha {

// =============================================================================
// 1. Two-Level Unstructured Galerkin Aggregation AMG + PCG-AMG
// =============================================================================
UnstructuredAMG UnstructuredAMG::build(const CSRMatrix& A) {
    UnstructuredAMG amg;
    const int n = A.n;
    amg.n_fine = n;
    amg.agg_of_fine.assign(static_cast<size_t>(n), -1);

    // Compute max off-diagonal magnitude per row for strong-connection threshold
    std::vector<double> max_off(static_cast<size_t>(n), 0.0);
    for (int i = 0; i < n; ++i) {
        double m = 0.0;
        for (int p = A.row_ptr[static_cast<size_t>(i)];
             p < A.row_ptr[static_cast<size_t>(i + 1)]; ++p) {
            int j = A.col_idx[static_cast<size_t>(p)];
            if (j != i) m = std::max(m, std::fabs(A.values[static_cast<size_t>(p)]));
        }
        max_off[static_cast<size_t>(i)] = m;
    }

    // Pass 1: Seed unaggregated nodes whose strongly coupled neighborhood is unaggregated
    int n_agg = 0;
    constexpr double theta = 0.20;
    for (int i = 0; i < n; ++i) {
        if (amg.agg_of_fine[static_cast<size_t>(i)] != -1) continue;
        bool all_free = true;
        for (int p = A.row_ptr[static_cast<size_t>(i)];
             p < A.row_ptr[static_cast<size_t>(i + 1)]; ++p) {
            int j = A.col_idx[static_cast<size_t>(p)];
            if (j != i &&
                std::fabs(A.values[static_cast<size_t>(p)]) >= theta * max_off[static_cast<size_t>(i)]) {
                if (amg.agg_of_fine[static_cast<size_t>(j)] != -1) {
                    all_free = false;
                    break;
                }
            }
        }
        if (all_free) {
            int agg_id = n_agg++;
            amg.agg_of_fine[static_cast<size_t>(i)] = agg_id;
            for (int p = A.row_ptr[static_cast<size_t>(i)];
                 p < A.row_ptr[static_cast<size_t>(i + 1)]; ++p) {
                int j = A.col_idx[static_cast<size_t>(p)];
                if (j != i &&
                    std::fabs(A.values[static_cast<size_t>(p)]) >= theta * max_off[static_cast<size_t>(i)]) {
                    amg.agg_of_fine[static_cast<size_t>(j)] = agg_id;
                }
            }
        }
    }

    // Pass 2: Attach remaining unaggregated cells to strongest aggregated neighbor
    for (int pass = 0; pass < 3; ++pass) {
        for (int i = 0; i < n; ++i) {
            if (amg.agg_of_fine[static_cast<size_t>(i)] != -1) continue;
            int best_agg = -1;
            double best_w = -1.0;
            for (int p = A.row_ptr[static_cast<size_t>(i)];
                 p < A.row_ptr[static_cast<size_t>(i + 1)]; ++p) {
                int j = A.col_idx[static_cast<size_t>(p)];
                int aj = amg.agg_of_fine[static_cast<size_t>(j)];
                if (j != i && aj != -1) {
                    double w = std::fabs(A.values[static_cast<size_t>(p)]);
                    if (w > best_w) {
                        best_w = w;
                        best_agg = aj;
                    }
                }
            }
            if (best_agg != -1) amg.agg_of_fine[static_cast<size_t>(i)] = best_agg;
        }
    }
    for (int i = 0; i < n; ++i) {
        if (amg.agg_of_fine[static_cast<size_t>(i)] == -1) {
            amg.agg_of_fine[static_cast<size_t>(i)] = n_agg++;
        }
    }
    amg.n_coarse = n_agg;

    // Assemble Galerkin coarse matrix A_c = P^T A P (dense for Cholesky + CSR)
    const int nc = amg.n_coarse;
    CSRBuilder cbld(nc);
    std::vector<double> Ac_dense(static_cast<size_t>(nc * nc), 0.0);
    for (int i = 0; i < n; ++i) {
        int I = amg.agg_of_fine[static_cast<size_t>(i)];
        for (int p = A.row_ptr[static_cast<size_t>(i)];
             p < A.row_ptr[static_cast<size_t>(i + 1)]; ++p) {
            int j = A.col_idx[static_cast<size_t>(p)];
            int J = amg.agg_of_fine[static_cast<size_t>(j)];
            double v = A.values[static_cast<size_t>(p)];
            cbld.add(I, J, v);
            Ac_dense[static_cast<size_t>(I * nc + J)] += v;
        }
    }
    amg.A_coarse = cbld.finalize();

    // Dense Cholesky factorization L L^T = Ac_dense (SPD since A is SPD and P has full column rank)
    amg.dense_L_coarse.assign(static_cast<size_t>(nc * nc), 0.0);
    for (int i = 0; i < nc; ++i) {
        for (int j = 0; j <= i; ++j) {
            double sum = Ac_dense[static_cast<size_t>(i * nc + j)];
            for (int k = 0; k < j; ++k) {
                sum -= amg.dense_L_coarse[static_cast<size_t>(i * nc + k)] *
                       amg.dense_L_coarse[static_cast<size_t>(j * nc + k)];
            }
            if (i == j) {
                amg.dense_L_coarse[static_cast<size_t>(i * nc + i)] =
                    std::sqrt(std::max(sum, 1e-14));
            } else {
                amg.dense_L_coarse[static_cast<size_t>(i * nc + j)] =
                    sum / amg.dense_L_coarse[static_cast<size_t>(j * nc + j)];
            }
        }
    }
    return amg;
}

void UnstructuredAMG::apply_vcycle(const CSRMatrix& A, const std::vector<double>& r,
                                   std::vector<double>& z, ThreadPool& pool) const {
    const int n = n_fine;
    const int nc = n_coarse;
    constexpr double omega = 0.72;
    z.assign(static_cast<size_t>(n), 0.0);
    std::vector<double> Az(static_cast<size_t>(n), 0.0);

    // 2 Symmetric Damped-Jacobi Pre-Smoothing Sweeps
    for (int s = 0; s < 2; ++s) {
        if (s == 0) {
            pool.parallel_for(n, [&](int i) {
                auto idx = static_cast<size_t>(i);
                z[idx] = omega * A.inv_diag[idx] * r[idx];
            });
        } else {
            A.spmv(z, Az, pool);
            pool.parallel_for(n, [&](int i) {
                auto idx = static_cast<size_t>(i);
                z[idx] += omega * A.inv_diag[idx] * (r[idx] - Az[idx]);
            });
        }
    }

    // Fine residual & restriction r_c = P^T (r - A z)
    A.spmv(z, Az, pool);
    std::vector<double> rc(static_cast<size_t>(nc), 0.0);
    for (int i = 0; i < n; ++i) {
        auto idx = static_cast<size_t>(i);
        rc[static_cast<size_t>(agg_of_fine[idx])] += (r[idx] - Az[idx]);
    }

    // Exact coarse Cholesky solve: L y = rc, L^T ec = y
    std::vector<double> y(static_cast<size_t>(nc), 0.0);
    std::vector<double> ec(static_cast<size_t>(nc), 0.0);
    for (int i = 0; i < nc; ++i) {
        double sum = rc[static_cast<size_t>(i)];
        for (int k = 0; k < i; ++k) {
            sum -= dense_L_coarse[static_cast<size_t>(i * nc + k)] * y[static_cast<size_t>(k)];
        }
        y[static_cast<size_t>(i)] = sum / dense_L_coarse[static_cast<size_t>(i * nc + i)];
    }
    for (int i = nc - 1; i >= 0; --i) {
        double sum = y[static_cast<size_t>(i)];
        for (int k = i + 1; k < nc; ++k) {
            sum -= dense_L_coarse[static_cast<size_t>(k * nc + i)] * ec[static_cast<size_t>(k)];
        }
        ec[static_cast<size_t>(i)] = sum / dense_L_coarse[static_cast<size_t>(i * nc + i)];
    }

    // Piecewise-constant prolongation z += P * ec
    pool.parallel_for(n, [&](int i) {
        auto idx = static_cast<size_t>(i);
        z[idx] += ec[static_cast<size_t>(agg_of_fine[idx])];
    });

    // 2 Symmetric Damped-Jacobi Post-Smoothing Sweeps
    for (int s = 0; s < 2; ++s) {
        A.spmv(z, Az, pool);
        pool.parallel_for(n, [&](int i) {
            auto idx = static_cast<size_t>(i);
            z[idx] += omega * A.inv_diag[idx] * (r[idx] - Az[idx]);
        });
    }
}

LinearSolveStats solve_pcg_amg(const CSRMatrix& A, const UnstructuredAMG& amg,
                               const std::vector<double>& b, std::vector<double>& x,
                               double tol, int max_iter, ThreadPool& pool) {
    const int n = A.n;
    std::vector<double> r(static_cast<size_t>(n), 0.0);
    std::vector<double> z(static_cast<size_t>(n), 0.0);
    std::vector<double> p(static_cast<size_t>(n), 0.0);
    std::vector<double> Ap(static_cast<size_t>(n), 0.0);

    A.spmv(x, Ap, pool);
    for (int i = 0; i < n; ++i) {
        auto idx = static_cast<size_t>(i);
        r[idx] = b[idx] - Ap[idx];
    }

    double b_norm = std::sqrt(std::max(dot_parallel(b, b, pool), 1e-30));
    double r_norm = std::sqrt(dot_parallel(r, r, pool));
    LinearSolveStats stats;
    stats.initial_residual = r_norm / b_norm;
    stats.final_residual = stats.initial_residual;
    if (stats.initial_residual <= tol) {
        stats.converged = true;
        return stats;
    }

    amg.apply_vcycle(A, r, z, pool);
    p = z;
    double rz_old = dot_parallel(r, z, pool);

    for (int iter = 1; iter <= max_iter; ++iter) {
        A.spmv(p, Ap, pool);
        double pAp = dot_parallel(p, Ap, pool);
        if (std::fabs(pAp) < 1e-30) break;
        double alpha = rz_old / pAp;

        pool.parallel_for(n, [&](int i) {
            auto idx = static_cast<size_t>(i);
            x[idx] += alpha * p[idx];
            r[idx] -= alpha * Ap[idx];
        });

        r_norm = std::sqrt(dot_parallel(r, r, pool));
        stats.iterations = iter;
        stats.final_residual = r_norm / b_norm;
        if (stats.final_residual <= tol) {
            stats.converged = true;
            return stats;
        }

        amg.apply_vcycle(A, r, z, pool);
        double rz_new = dot_parallel(r, z, pool);
        double beta = rz_new / std::max(rz_old, 1e-30);
        pool.parallel_for(n, [&](int i) {
            auto idx = static_cast<size_t>(i);
            p[idx] = z[idx] + beta * p[idx];
        });
        rz_old = rz_new;
    }
    return stats;
}

// =============================================================================
// 2. Exact Unstructured Discrete Adjoint PDE Sensitivity Solver
// =============================================================================
DiscreteAdjointResult solve_unstructured_discrete_adjoint(const HybridMesh& mesh,
                                                          double gamma_uniform,
                                                          ThreadPool& pool) {
    constexpr double kPi = 3.14159265358979323846;
    const int nc = static_cast<int>(mesh.cells.size());
    constexpr double h_sink = 1.40;
    constexpr double h_wall = 3.50;
    constexpr double T_amb = 0.20;

    // 1. Obtain converged primal temperature T
    DiffFVMResult primal = solve_differentiable_thermal_fvm(mesh, gamma_uniform);
    const std::vector<double>& T = primal.temperature;

    // 2. Assemble transpose Jacobian (dR/dT)^T and parameter Jacobian dR_i / dgamma_k
    //    Residual for cell i:
    //      R_i(T, gamma) = h_sink * V_i * T_i - Q_vol_i
    //        + sum_{f in int(i)} 0.5*(gamma_i + gamma_nb)*(1 + 0.125*(T_i + T_nb))*(E_mag/d_PN)*(T_i - T_nb)
    //        + sum_{f in bnd(i)} g_robin(gamma_i, T_i)*(T_i - T_amb) = 0
    CSRBuilder JT_bld(nc);
    std::vector<std::vector<std::pair<int, double>>> dR_dgamma_cols(static_cast<size_t>(nc));

    for (int i = 0; i < nc; ++i) {
        const Cell& cell = mesh.cells[static_cast<size_t>(i)];
        double Ti = T[static_cast<size_t>(i)];
        double qv = (4.0 * std::sin(kPi * cell.centroid.x) * std::sin(kPi * cell.centroid.y) + 0.8) *
                    cell.volume;
        (void)qv;

        double dRi_dTi = h_sink * cell.volume;
        double dRi_dgi = 0.0;

        for (size_t k = 0; k < cell.faces.size(); ++k) {
            const Face& f = mesh.faces[static_cast<size_t>(cell.faces[k])];
            double geom = f.E_mag / f.dist_PN;
            if (!f.is_boundary) {
                int nb = (f.owner == i) ? f.neighbor : f.owner;
                double Tnb = T[static_cast<size_t>(nb)];
                // F_ij(Ti, Tnb, gi, gnb) = 0.5*(gi + gnb) * (1 + 0.125*(Ti + Tnb)) * geom * (Ti - Tnb)
                // Differentiate w.r.t. Ti and Tnb via exact Dual<double>
                auto eval_int_flux = [&](Dual dTi, Dual dTnb, Dual dgi, Dual dgnb) -> Dual {
                    Dual g_face = Dual(0.5, 0.0) * (dgi + dgnb);
                    Dual k_eff = g_face * (Dual(1.0, 0.0) + Dual(0.125, 0.0) * (dTi + dTnb));
                    return k_eff * Dual(geom, 0.0) * (dTi - dTnb);
                };
                double dF_dTi = eval_int_flux(Dual(Ti, 1.0), Dual(Tnb, 0.0),
                                              Dual(gamma_uniform, 0.0), Dual(gamma_uniform, 0.0)).dot;
                double dF_dTnb = eval_int_flux(Dual(Ti, 0.0), Dual(Tnb, 1.0),
                                               Dual(gamma_uniform, 0.0), Dual(gamma_uniform, 0.0)).dot;
                double dF_dgi = eval_int_flux(Dual(Ti, 0.0), Dual(Tnb, 0.0),
                                              Dual(gamma_uniform, 1.0), Dual(gamma_uniform, 0.0)).dot;
                double dF_dgnb = eval_int_flux(Dual(Ti, 0.0), Dual(Tnb, 0.0),
                                               Dual(gamma_uniform, 0.0), Dual(gamma_uniform, 1.0)).dot;

                dRi_dTi += dF_dTi;
                // Transpose entry: (J_T^T)_{nb, i} = dR_i / dT_{nb}
                JT_bld.add(nb, i, dF_dTnb);
                dRi_dgi += dF_dgi;
                dR_dgamma_cols[static_cast<size_t>(nb)].push_back({i, dF_dgnb});
            } else {
                auto eval_bnd_flux = [&](Dual dTi, Dual dgi) -> Dual {
                    Dual k_eff = dgi * (Dual(1.0, 0.0) + Dual(0.25, 0.0) * dTi);
                    Dual g_cond = k_eff * Dual(geom, 0.0);
                    Dual g_conv(h_wall * f.area, 0.0);
                    Dual g_robin = (g_cond * g_conv) / (g_cond + g_conv);
                    return g_robin * (dTi - Dual(T_amb, 0.0));
                };
                dRi_dTi += eval_bnd_flux(Dual(Ti, 1.0), Dual(gamma_uniform, 0.0)).dot;
                dRi_dgi += eval_bnd_flux(Dual(Ti, 0.0), Dual(gamma_uniform, 1.0)).dot;
            }
        }
        JT_bld.add(i, i, dRi_dTi);
        dR_dgamma_cols[static_cast<size_t>(i)].push_back({i, dRi_dgi});
    }

    CSRMatrix JT = JT_bld.finalize();

    // 3. Assemble adjoint RHS: -dJ/dT_i, where J = sum_i V_i * (T_i^2 + 0.1 * gamma_i * T_i)
    std::vector<double> adj_rhs(static_cast<size_t>(nc), 0.0);
    std::vector<double> lambda(static_cast<size_t>(nc), 0.0);
    for (int i = 0; i < nc; ++i) {
        auto idx = static_cast<size_t>(i);
        double V = mesh.cells[idx].volume;
        adj_rhs[idx] = -V * (2.0 * T[idx] + 0.1 * gamma_uniform);
    }

    // Solve single linear adjoint system (dR/dT)^T lambda = -(dJ/dT)^T
    solve_bicgstab(JT, adj_rhs, lambda, 1e-14, 1000, pool);

    // 4. Evaluate all N_c cell design sensitivities dJ/dgamma_k = dJ_partial/dgamma_k + sum_i lambda_i * dR_i/dgamma_k
    DiscreteAdjointResult res;
    res.objective_J = primal.objective_J;
    res.temperature = T;
    res.adjoint_lambda = lambda;
    res.cell_sensitivities.assign(static_cast<size_t>(nc), 0.0);
    double total_sens = 0.0;

    for (int k = 0; k < nc; ++k) {
        auto idx = static_cast<size_t>(k);
        double dJk = mesh.cells[idx].volume * (0.1 * T[idx]);
        for (const auto& [row_i, val] : dR_dgamma_cols[idx]) {
            dJk += lambda[static_cast<size_t>(row_i)] * val;
        }
        res.cell_sensitivities[idx] = dJk;
        total_sens += dJk;
    }
    res.dJ_dgamma_global = total_sens;
    return res;
}

// =============================================================================
// 3. Hardware SIMD Vectorized (ARM64 NEON float64x2_t FMA) ELLPACK SpMV
// =============================================================================
ELLPACKMatrix ELLPACKMatrix::from_csr(const CSRMatrix& csr) {
    ELLPACKMatrix ell;
    ell.n = csr.n;
    int max_w = 0;
    for (int i = 0; i < csr.n; ++i) {
        int w = csr.row_ptr[static_cast<size_t>(i + 1)] - csr.row_ptr[static_cast<size_t>(i)];
        max_w = std::max(max_w, w);
    }
    if (max_w % 2 != 0) max_w += 1;  // Pad to even width for dual-lane 128-bit float64x2_t NEON FMA
    ell.max_nnz_per_row = max_w;
    ell.col_idx.assign(static_cast<size_t>(csr.n * max_w), 0);
    ell.values.assign(static_cast<size_t>(csr.n * max_w), 0.0);

    for (int i = 0; i < csr.n; ++i) {
        int start = csr.row_ptr[static_cast<size_t>(i)];
        int end = csr.row_ptr[static_cast<size_t>(i + 1)];
        for (int p = start; p < end; ++p) {
            size_t slot = static_cast<size_t>(i * max_w + (p - start));
            ell.col_idx[slot] = csr.col_idx[static_cast<size_t>(p)];
            ell.values[slot] = csr.values[static_cast<size_t>(p)];
        }
    }
    return ell;
}

void ELLPACKMatrix::spmv_simd(const std::vector<double>& x, std::vector<double>& y,
                              ThreadPool& pool) const {
    const int W = max_nnz_per_row;
    const double* x_ptr = x.data();
    double* y_ptr = y.data();
    const int* c_ptr = col_idx.data();
    const double* v_ptr = values.data();

    pool.parallel_for(n, [&](int i) {
        const int* row_c = c_ptr + static_cast<size_t>(i * W);
        const double* row_v = v_ptr + static_cast<size_t>(i * W);
#if defined(__aarch64__) || defined(_M_ARM64)
        float64x2_t acc = vdupq_n_f64(0.0);
        for (int k = 0; k < W; k += 2) {
            float64x2_t v_pair = vld1q_f64(row_v + k);
            double x_pair_arr[2] = {x_ptr[row_c[k]], x_ptr[row_c[k + 1]]};
            float64x2_t x_pair = vld1q_f64(x_pair_arr);
            acc = vfmaq_f64(acc, v_pair, x_pair);
        }
        y_ptr[i] = vgetq_lane_f64(acc, 0) + vgetq_lane_f64(acc, 1);
#else
        double sum = 0.0;
        for (int k = 0; k < W; ++k) {
            sum += row_v[k] * x_ptr[row_c[k]];
        }
        y_ptr[i] = sum;
#endif
    });
}

}  // namespace anupravaha
