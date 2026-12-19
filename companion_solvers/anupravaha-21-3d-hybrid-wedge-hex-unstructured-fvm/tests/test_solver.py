import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_3d_hybrid_wedge_hex_fvm

def test_3d_gcl_and_wlsq():
    res = run_3d_hybrid_wedge_hex_fvm()
    assert res["n_cells_3d"] == 96
    assert res["max_gcl_3d"] < 1e-13
    assert res["vol_err"] < 1e-12
    assert res["wlsq3d_linear_err"] < 1e-13
