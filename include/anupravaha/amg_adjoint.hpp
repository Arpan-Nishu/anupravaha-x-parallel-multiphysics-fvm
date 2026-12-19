#pragma once

#include <vector>

#include "anupravaha/linalg.hpp"
#include "anupravaha/mesh.hpp"
#include "anupravaha/parallel.hpp"

namespace anupravaha {

// -----------------------------------------------------------------------------
// 1. Two-Level Unstructured Galerkin Aggregation Algebraic Multigrid (AMG-PCG)
//    A_c = P^T A P over greedy strong-coupling unstructured cell aggregates
// -----------------------------------------------------------------------------
struct UnstructuredAMG {
    int n_fine{0};
    int n_coarse{0};
    std::vector<int> agg_of_fine;        // aggregate index [0..n_coarse-1] per fine cell
    CSRMatrix A_coarse;                  // Galerkin coarse operator P^T A P
    std::vector<double> dense_L_coarse;  // Cholesky factor of SPD A_coarse for exact coarse solve

    static UnstructuredAMG build(const CSRMatrix& A);
    void apply_vcycle(const CSRMatrix& A, const std::vector<double>& r,
                      std::vector<double>& z, ThreadPool& pool) const;
};

LinearSolveStats solve_pcg_amg(const CSRMatrix& A, const UnstructuredAMG& amg,
                               const std::vector<double>& b, std::vector<double>& x,
                               double tol, int max_iter, ThreadPool& pool);

// -----------------------------------------------------------------------------
// 2. Exact Unstructured Discrete Adjoint PDE Sensitivity Engine
//    Solves A(gamma) T = b and A(gamma)^T lambda = -(dJ/dT)^T, yielding all
//    N_cells local cell-conductivity sensitivities dJ/dgamma_P in ONE solve
// -----------------------------------------------------------------------------
struct DiscreteAdjointResult {
    double objective_J{0.0};
    double dJ_dgamma_global{0.0};           // Sum_P dJ/dgamma_P (matches scalar Dual<double> AD!)
    std::vector<double> temperature;
    std::vector<double> adjoint_lambda;
    std::vector<double> cell_sensitivities; // dJ/dgamma_P for topology optimization
};

DiscreteAdjointResult solve_unstructured_discrete_adjoint(const HybridMesh& mesh,
                                                          double gamma_uniform,
                                                          ThreadPool& pool);

// -----------------------------------------------------------------------------
// 3. Hardware SIMD Vectorized (ARM64 NEON 128-bit FMA float64x2_t / Portable)
//    Padded ELLPACK Sparse Matrix-Vector Product for Unstructured FVM Stencils
// -----------------------------------------------------------------------------
struct ELLPACKMatrix {
    int n{0};
    int max_nnz_per_row{0};  // Padded to even width for dual-lane float64x2_t SIMD FMA
    std::vector<int> col_idx;
    std::vector<double> values;

    static ELLPACKMatrix from_csr(const CSRMatrix& csr);
    void spmv_simd(const std::vector<double>& x, std::vector<double>& y,
                   ThreadPool& pool) const;
};

}  // namespace anupravaha
