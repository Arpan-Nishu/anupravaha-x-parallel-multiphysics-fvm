#pragma once

#ifdef __cplusplus
extern "C" {
#endif

// C-ABI Shared-Library Interface (`libanupravaha.dylib` / `libanupravaha.so`)
// Enables Zero-Copy Python NumPy `ctypes` & Julia/Fortran SciML Interoperability

typedef struct {
    int num_cells;
    int num_faces;
    int original_bandwidth;
    int rcm_bandwidth;
    double compression_ratio;
    double max_gcl_residual;
    double linear_wlsq_error;
} AnuMesh2DStats;

typedef struct {
    int num_cells;
    int num_wedges;
    int num_hexes;
    double max_gcl3d_residual;
    double linear_wlsq3d_error;
    double mms_l2_error;
} AnuMesh3DStats;

// 1. Analyze 2D skewed hybrid unstructured Tri+Quad mesh, GCL, WLSQ & RCM ordering
AnuMesh2DStats anu_analyze_hybrid_2d(int nx, int ny, double skew_amp, int num_threads);

// 2. Analyze 3D skewed hybrid unstructured Wedge+Hexahedron mesh, 3D GCL, 3D WLSQ & 3D MMS
AnuMesh3DStats anu_solve_hybrid_3d_mms(int n_sub, double skew_amp, int num_threads);

// 3. Compute exact unstructured Discrete Adjoint cell sensitivities into caller NumPy buffer
//    `out_sensitivities` and `out_temperature` must have length >= num_cells of build_hybrid_box(nx, ny)
int anu_discrete_adjoint_sensitivities(int nx, int ny, double skew_amp, double gamma_val,
                                       double* out_objective, double* out_total_dJ_dgamma,
                                       double* out_temperature, double* out_sensitivities,
                                       int max_buffer_len);

typedef struct {
    int gmres_jacobi_iters;
    int gmres_ilu0_iters;
    double gmres_speedup;
    double piso_ke_rel_error;
    double piso_max_div;
    double cht_interface_temp_K;
    double cht_flux_rel_err;
    double cavity3d_ku_rmse;
} AnuV6FrontierStats;

// 4. Run v6.0.0 ILU(0)-GMRES, Unsteady 2-Stage PISO, Monolithic CHT & 3D Wedge+Hex SIMPLE
//    and optionally export CSV curves to `results/` when `write_csvs != 0`
AnuV6FrontierStats anu_run_v6_frontier_benchmarks(int write_csvs, int num_threads);

typedef struct {
    double clsvof_laplace_rel_err;
    double clsvof_mass_drift;
    double ibm_cd_bluff;
    double ibm_cd_myring_auv;
    double ibm_drag_reduction_pct;
    int cheb_amg_iters;
    double cheb_amg_speedup;
    double fno2d_rel_l2_err;
    double fno2d_speedup;
    double topopt_compliance_drop_pct;
} AnuV7MultiphysicsSciMLStats;

// 5. Run v7.0.0 CLSVOF Young-Laplace, Micro-AUV IBM, Sync-Free Chebyshev-AMG,
//    Native C++20 Spectral FNO-2D & Closed-Loop Discrete-Adjoint Topology Optimization
AnuV7MultiphysicsSciMLStats anu_run_v7_multiphysics_sciml_benchmarks(int write_csvs,
                                                                     int num_threads);

typedef struct {
    int amr_cells;
    int amr_uniform_fine_cells;
    double amr_error_drop_factor;
    double p1_rad_enhancement_ratio;
    double p1_rad_balance_err;
    double mhd_ha8_rel_l2_err;
    double dg_p2_order;
    double dg_p2_gain_over_fvm1;
    double mixed_fp32_fp64_parity;
} AnuV8ExascaleStats;

// 6. Run v8.0.0 Conforming Kelly AMR, P1 Radiation, Hartmann MHD, Modal RKDG-P2 & Mixed FP32/FP64
AnuV8ExascaleStats anu_run_v8_exascale_benchmarks(int write_csvs, int num_threads);

#ifdef __cplusplus
}
#endif
