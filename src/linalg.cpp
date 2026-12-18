#include "anupravaha/linalg.hpp"

#include <algorithm>
#include <cmath>

namespace anupravaha {

CSRBuilder::CSRBuilder(int n) : n_(n), rows_(static_cast<size_t>(n)) {
    for (auto& r : rows_) r.reserve(6);
}

void CSRBuilder::add(int row, int col, double val) {
    auto& r = rows_[static_cast<size_t>(row)];
    for (auto& kv : r) {
        if (kv.first == col) {
            kv.second += val;
            return;
        }
    }
    r.emplace_back(col, val);
}

void CSRBuilder::set_pinned_row(int row, double diag_val) {
    auto& r = rows_[static_cast<size_t>(row)];
    r.clear();
    r.emplace_back(row, diag_val);
}

CSRMatrix CSRBuilder::finalize() const {
    CSRMatrix mat;
    mat.n = n_;
    mat.row_ptr.assign(static_cast<size_t>(n_ + 1), 0);
    mat.inv_diag.assign(static_cast<size_t>(n_), 1.0);

    size_t nnz = 0;
    for (int i = 0; i < n_; ++i) {
        nnz += rows_[static_cast<size_t>(i)].size();
    }
    mat.col_idx.reserve(nnz);
    mat.values.reserve(nnz);

    for (int i = 0; i < n_; ++i) {
        auto row = rows_[static_cast<size_t>(i)];
        std::sort(row.begin(), row.end(),
                  [](const auto& a, const auto& b) { return a.first < b.first; });
        mat.row_ptr[static_cast<size_t>(i)] = static_cast<int>(mat.col_idx.size());
        double diag = 1.0;
        for (const auto& kv : row) {
            mat.col_idx.push_back(kv.first);
            mat.values.push_back(kv.second);
            if (kv.first == i && std::fabs(kv.second) > 1e-30) {
                diag = kv.second;
            }
        }
        mat.inv_diag[static_cast<size_t>(i)] = 1.0 / diag;
    }
    mat.row_ptr[static_cast<size_t>(n_)] = static_cast<int>(mat.col_idx.size());
    return mat;
}

void CSRMatrix::spmv(const std::vector<double>& x, std::vector<double>& y,
                     ThreadPool& pool) const {
    if (static_cast<int>(y.size()) != n) y.resize(static_cast<size_t>(n));
    pool.parallel_for(n, [&](int i) {
        double sum = 0.0;
        int start = row_ptr[static_cast<size_t>(i)];
        int end = row_ptr[static_cast<size_t>(i + 1)];
        for (int k = start; k < end; ++k) {
            sum += values[static_cast<size_t>(k)] *
                   x[static_cast<size_t>(col_idx[static_cast<size_t>(k)])];
        }
        y[static_cast<size_t>(i)] = sum;
    });
}

double dot_parallel(const std::vector<double>& a, const std::vector<double>& b,
                    ThreadPool& pool) {
    const int n = static_cast<int>(a.size());
    return pool.parallel_reduce_sum(
        n, [&](int i) { return a[static_cast<size_t>(i)] * b[static_cast<size_t>(i)]; });
}

LinearSolveStats solve_pcg(const CSRMatrix& A, const std::vector<double>& b,
                           std::vector<double>& x, double tol, int max_iter,
                           ThreadPool& pool) {
    const int n = A.n;
    std::vector<double> r(static_cast<size_t>(n)), z(static_cast<size_t>(n)),
        p(static_cast<size_t>(n)), Ap(static_cast<size_t>(n));

    A.spmv(x, Ap, pool);
    pool.parallel_for(n, [&](int i) {
        size_t idx = static_cast<size_t>(i);
        r[idx] = b[idx] - Ap[idx];
        z[idx] = A.inv_diag[idx] * r[idx];
        p[idx] = z[idx];
    });

    double b_norm = std::sqrt(std::max(dot_parallel(b, b, pool), 1e-30));
    double r_norm = std::sqrt(dot_parallel(r, r, pool));
    LinearSolveStats stats{0, r_norm / b_norm, r_norm / b_norm, false};
    if (stats.final_residual <= tol) {
        stats.converged = true;
        return stats;
    }

    double rz_old = dot_parallel(r, z, pool);
    for (int iter = 1; iter <= max_iter; ++iter) {
        A.spmv(p, Ap, pool);
        double pAp = dot_parallel(p, Ap, pool);
        if (std::fabs(pAp) < 1e-30) break;
        double alpha = rz_old / pAp;

        pool.parallel_for(n, [&](int i) {
            size_t idx = static_cast<size_t>(i);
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

        pool.parallel_for(n, [&](int i) {
            size_t idx = static_cast<size_t>(i);
            z[idx] = A.inv_diag[idx] * r[idx];
        });
        double rz_new = dot_parallel(r, z, pool);
        double beta = rz_new / std::max(rz_old, 1e-30);
        rz_old = rz_new;

        pool.parallel_for(n, [&](int i) {
            size_t idx = static_cast<size_t>(i);
            p[idx] = z[idx] + beta * p[idx];
        });
    }
    return stats;
}

LinearSolveStats solve_bicgstab(const CSRMatrix& A, const std::vector<double>& b,
                                std::vector<double>& x, double tol, int max_iter,
                                ThreadPool& pool) {
    const int n = A.n;
    std::vector<double> r(static_cast<size_t>(n)), r_hat(static_cast<size_t>(n)),
        p(static_cast<size_t>(n), 0.0), v(static_cast<size_t>(n), 0.0),
        p_hat(static_cast<size_t>(n)), s(static_cast<size_t>(n)),
        s_hat(static_cast<size_t>(n)), t(static_cast<size_t>(n));

    A.spmv(x, v, pool);
    pool.parallel_for(n, [&](int i) {
        size_t idx = static_cast<size_t>(i);
        r[idx] = b[idx] - v[idx];
        r_hat[idx] = r[idx];
        v[idx] = 0.0;
    });

    double b_norm = std::sqrt(std::max(dot_parallel(b, b, pool), 1e-30));
    double r_norm = std::sqrt(dot_parallel(r, r, pool));
    LinearSolveStats stats{0, r_norm / b_norm, r_norm / b_norm, false};
    if (stats.final_residual <= tol) {
        stats.converged = true;
        return stats;
    }

    double rho_old = 1.0, alpha = 1.0, omega = 1.0;
    for (int iter = 1; iter <= max_iter; ++iter) {
        double rho_new = dot_parallel(r_hat, r, pool);
        if (std::fabs(rho_new) < 1e-30) break;
        if (iter == 1) {
            pool.parallel_for(n, [&](int i) {
                p[static_cast<size_t>(i)] = r[static_cast<size_t>(i)];
            });
        } else {
            double beta = (rho_new / rho_old) * (alpha / std::max(std::fabs(omega), 1e-30)) *
                          (omega >= 0.0 ? 1.0 : -1.0);
            pool.parallel_for(n, [&](int i) {
                size_t idx = static_cast<size_t>(i);
                p[idx] = r[idx] + beta * (p[idx] - omega * v[idx]);
            });
        }

        pool.parallel_for(n, [&](int i) {
            size_t idx = static_cast<size_t>(i);
            p_hat[idx] = A.inv_diag[idx] * p[idx];
        });
        A.spmv(p_hat, v, pool);

        double rhat_v = dot_parallel(r_hat, v, pool);
        if (std::fabs(rhat_v) < 1e-30) break;
        alpha = rho_new / rhat_v;

        pool.parallel_for(n, [&](int i) {
            size_t idx = static_cast<size_t>(i);
            s[idx] = r[idx] - alpha * v[idx];
        });

        double s_norm = std::sqrt(dot_parallel(s, s, pool));
        if (s_norm / b_norm <= tol) {
            pool.parallel_for(n, [&](int i) {
                size_t idx = static_cast<size_t>(i);
                x[idx] += alpha * p_hat[idx];
            });
            stats.iterations = iter;
            stats.final_residual = s_norm / b_norm;
            stats.converged = true;
            return stats;
        }

        pool.parallel_for(n, [&](int i) {
            size_t idx = static_cast<size_t>(i);
            s_hat[idx] = A.inv_diag[idx] * s[idx];
        });
        A.spmv(s_hat, t, pool);

        double tt = dot_parallel(t, t, pool);
        if (tt < 1e-30) break;
        omega = dot_parallel(t, s, pool) / tt;

        pool.parallel_for(n, [&](int i) {
            size_t idx = static_cast<size_t>(i);
            x[idx] += alpha * p_hat[idx] + omega * s_hat[idx];
            r[idx] = s[idx] - omega * t[idx];
        });

        r_norm = std::sqrt(dot_parallel(r, r, pool));
        stats.iterations = iter;
        stats.final_residual = r_norm / b_norm;
        if (stats.final_residual <= tol) {
            stats.converged = true;
            return stats;
        }
        if (std::fabs(omega) < 1e-30) break;
        rho_old = rho_new;
    }
    return stats;
}

}  // namespace anupravaha
