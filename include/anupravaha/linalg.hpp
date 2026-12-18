#pragma once

#include <utility>
#include <vector>

#include "anupravaha/parallel.hpp"

namespace anupravaha {

struct CSRMatrix {
    int n{0};
    std::vector<int> row_ptr;
    std::vector<int> col_idx;
    std::vector<double> values;
    std::vector<double> inv_diag;

    void spmv(const std::vector<double>& x, std::vector<double>& y, ThreadPool& pool) const;
};

class CSRBuilder {
public:
    explicit CSRBuilder(int n);
    void add(int row, int col, double val);
    void set_pinned_row(int row, double diag_val = 1.0);
    CSRMatrix finalize() const;

private:
    int n_{0};
    std::vector<std::vector<std::pair<int, double>>> rows_;
};

struct LinearSolveStats {
    int iterations{0};
    double initial_residual{0.0};
    double final_residual{0.0};
    bool converged{false};
};

double dot_parallel(const std::vector<double>& a, const std::vector<double>& b,
                    ThreadPool& pool);

LinearSolveStats solve_pcg(const CSRMatrix& A, const std::vector<double>& b,
                           std::vector<double>& x, double tol, int max_iter,
                           ThreadPool& pool);

LinearSolveStats solve_bicgstab(const CSRMatrix& A, const std::vector<double>& b,
                                std::vector<double>& x, double tol, int max_iter,
                                ThreadPool& pool);

}  // namespace anupravaha
