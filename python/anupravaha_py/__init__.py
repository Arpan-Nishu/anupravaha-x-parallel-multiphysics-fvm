"""
Zero-Copy Python `ctypes` Bindings to the Compiled C++20 `libanupravaha` Engine.
Bridges Python SciML (`FNO-2D`, `PINNs`, `MeshGraphNets`, `Adjoint`) directly to
native C++20 2D/3D Hybrid Unstructured Mesh, RCM, WLSQ, and Discrete Adjoint kernels.
"""

import ctypes
import os
import sys
import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.abspath(os.path.join(_HERE, "..", ".."))
_DYLIB = os.path.join(_ROOT, "lib", "libanupravaha.dylib")
_SO = os.path.join(_ROOT, "lib", "libanupravaha.so")
_LIB_PATH = _DYLIB if (sys.platform == "darwin" and os.path.exists(_DYLIB)) else _SO


class AnuMesh2DStats(ctypes.Structure):
    _fields_ = [
        ("num_cells", ctypes.c_int),
        ("num_faces", ctypes.c_int),
        ("original_bandwidth", ctypes.c_int),
        ("rcm_bandwidth", ctypes.c_int),
        ("compression_ratio", ctypes.c_double),
        ("max_gcl_residual", ctypes.c_double),
        ("linear_wlsq_error", ctypes.c_double),
    ]


class AnuMesh3DStats(ctypes.Structure):
    _fields_ = [
        ("num_cells", ctypes.c_int),
        ("num_wedges", ctypes.c_int),
        ("num_hexes", ctypes.c_int),
        ("max_gcl3d_residual", ctypes.c_double),
        ("linear_wlsq3d_error", ctypes.c_double),
        ("mms_l2_error", ctypes.c_double),
    ]


class AnuV6FrontierStats(ctypes.Structure):
    _fields_ = [
        ("gmres_jacobi_iters", ctypes.c_int),
        ("gmres_ilu0_iters", ctypes.c_int),
        ("gmres_speedup", ctypes.c_double),
        ("piso_ke_rel_error", ctypes.c_double),
        ("piso_max_div", ctypes.c_double),
        ("cht_interface_temp_K", ctypes.c_double),
        ("cht_flux_rel_err", ctypes.c_double),
        ("cavity3d_ku_rmse", ctypes.c_double),
    ]


class AnuV7MultiphysicsSciMLStats(ctypes.Structure):
    _fields_ = [
        ("clsvof_laplace_rel_err", ctypes.c_double),
        ("clsvof_mass_drift", ctypes.c_double),
        ("ibm_cd_bluff", ctypes.c_double),
        ("ibm_cd_myring_auv", ctypes.c_double),
        ("ibm_drag_reduction_pct", ctypes.c_double),
        ("cheb_amg_iters", ctypes.c_int),
        ("cheb_amg_speedup", ctypes.c_double),
        ("fno2d_rel_l2_err", ctypes.c_double),
        ("fno2d_speedup", ctypes.c_double),
        ("topopt_compliance_drop_pct", ctypes.c_double),
    ]


class AnuV8ExascaleStats(ctypes.Structure):
    _fields_ = [
        ("amr_cells", ctypes.c_int),
        ("amr_uniform_fine_cells", ctypes.c_int),
        ("amr_error_drop_factor", ctypes.c_double),
        ("p1_rad_enhancement_ratio", ctypes.c_double),
        ("p1_rad_balance_err", ctypes.c_double),
        ("mhd_ha8_rel_l2_err", ctypes.c_double),
        ("dg_p2_order", ctypes.c_double),
        ("dg_p2_gain_over_fvm1", ctypes.c_double),
        ("mixed_fp32_fp64_parity", ctypes.c_double),
    ]


def _load_lib():
    lib = ctypes.CDLL(_LIB_PATH)
    lib.anu_analyze_hybrid_2d.argtypes = [
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_double,
        ctypes.c_int,
    ]
    lib.anu_analyze_hybrid_2d.restype = AnuMesh2DStats

    lib.anu_solve_hybrid_3d_mms.argtypes = [
        ctypes.c_int,
        ctypes.c_double,
        ctypes.c_int,
    ]
    lib.anu_solve_hybrid_3d_mms.restype = AnuMesh3DStats

    lib.anu_discrete_adjoint_sensitivities.argtypes = [
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.c_int,
    ]
    lib.anu_discrete_adjoint_sensitivities.restype = ctypes.c_int
    lib.anu_run_v6_frontier_benchmarks.argtypes = [ctypes.c_int, ctypes.c_int]
    lib.anu_run_v6_frontier_benchmarks.restype = AnuV6FrontierStats
    lib.anu_run_v7_multiphysics_sciml_benchmarks.argtypes = [ctypes.c_int, ctypes.c_int]
    lib.anu_run_v7_multiphysics_sciml_benchmarks.restype = AnuV7MultiphysicsSciMLStats
    lib.anu_run_v8_exascale_benchmarks.argtypes = [ctypes.c_int, ctypes.c_int]
    lib.anu_run_v8_exascale_benchmarks.restype = AnuV8ExascaleStats
    return lib


def analyze_hybrid_2d(nx=24, ny=24, skew_amp=0.12, num_threads=4):
    lib = _load_lib()
    s = lib.anu_analyze_hybrid_2d(nx, ny, skew_amp, num_threads)
    return {
        "num_cells": s.num_cells,
        "num_faces": s.num_faces,
        "original_bandwidth": s.original_bandwidth,
        "rcm_bandwidth": s.rcm_bandwidth,
        "compression_ratio": s.compression_ratio,
        "max_gcl_residual": s.max_gcl_residual,
        "linear_wlsq_error": s.linear_wlsq_error,
    }


def solve_hybrid_3d_mms(n_sub=8, skew_amp=0.10, num_threads=4):
    lib = _load_lib()
    s = lib.anu_solve_hybrid_3d_mms(n_sub, skew_amp, num_threads)
    return {
        "num_cells": s.num_cells,
        "num_wedges": s.num_wedges,
        "num_hexes": s.num_hexes,
        "max_gcl3d_residual": s.max_gcl3d_residual,
        "linear_wlsq3d_error": s.linear_wlsq3d_error,
        "mms_l2_error": s.mms_l2_error,
    }


def compute_discrete_adjoint_numpy(nx=16, ny=16, skew_amp=0.12, gamma_val=0.25):
    lib = _load_lib()
    max_cells = nx * ny * 3
    temp_buf = np.zeros(max_cells, dtype=np.float64)
    sens_buf = np.zeros(max_cells, dtype=np.float64)
    obj = ctypes.c_double(0.0)
    tot_sens = ctypes.c_double(0.0)

    nc = lib.anu_discrete_adjoint_sensitivities(
        nx,
        ny,
        skew_amp,
        gamma_val,
        ctypes.byref(obj),
        ctypes.byref(tot_sens),
        temp_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        sens_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        max_cells,
    )
    if nc <= 0:
        raise RuntimeError(f"Buffer too small, required {-nc} cells")
    return {
        "num_cells": nc,
        "objective_J": float(obj.value),
        "dJ_dgamma_global": float(tot_sens.value),
        "temperature": temp_buf[:nc].copy(),
        "cell_sensitivities": sens_buf[:nc].copy(),
    }


def run_v6_frontier_benchmarks(write_csvs=True, num_threads=4):
    lib = _load_lib()
    s = lib.anu_run_v6_frontier_benchmarks(1 if write_csvs else 0, num_threads)
    return {
        "gmres_jacobi_iters": s.gmres_jacobi_iters,
        "gmres_ilu0_iters": s.gmres_ilu0_iters,
        "gmres_speedup": s.gmres_speedup,
        "piso_ke_rel_error": s.piso_ke_rel_error,
        "piso_max_div": s.piso_max_div,
        "cht_interface_temp_K": s.cht_interface_temp_K,
        "cht_flux_rel_err": s.cht_flux_rel_err,
        "cavity3d_ku_rmse": s.cavity3d_ku_rmse,
    }


def run_v7_multiphysics_sciml_benchmarks(write_csvs=True, num_threads=4):
    lib = _load_lib()
    s = lib.anu_run_v7_multiphysics_sciml_benchmarks(1 if write_csvs else 0, num_threads)
    return {
        "clsvof_laplace_rel_err": s.clsvof_laplace_rel_err,
        "clsvof_mass_drift": s.clsvof_mass_drift,
        "ibm_cd_bluff": s.ibm_cd_bluff,
        "ibm_cd_myring_auv": s.ibm_cd_myring_auv,
        "ibm_drag_reduction_pct": s.ibm_drag_reduction_pct,
        "cheb_amg_iters": s.cheb_amg_iters,
        "cheb_amg_speedup": s.cheb_amg_speedup,
        "fno2d_rel_l2_err": s.fno2d_rel_l2_err,
        "fno2d_speedup": s.fno2d_speedup,
        "topopt_compliance_drop_pct": s.topopt_compliance_drop_pct,
    }


def run_v8_exascale_benchmarks(write_csvs=True, num_threads=4):
    lib = _load_lib()
    s = lib.anu_run_v8_exascale_benchmarks(1 if write_csvs else 0, num_threads)
    return {
        "amr_cells": s.amr_cells,
        "amr_uniform_fine_cells": s.amr_uniform_fine_cells,
        "amr_error_drop_factor": s.amr_error_drop_factor,
        "p1_rad_enhancement_ratio": s.p1_rad_enhancement_ratio,
        "p1_rad_balance_err": s.p1_rad_balance_err,
        "mhd_ha8_rel_l2_err": s.mhd_ha8_rel_l2_err,
        "dg_p2_order": s.dg_p2_order,
        "dg_p2_gain_over_fvm1": s.dg_p2_gain_over_fvm1,
        "mixed_fp32_fp64_parity": s.mixed_fp32_fp64_parity,
    }
