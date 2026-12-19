import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_exact_dmd_wake_benchmark

def test_dmd_strouhal_and_reconstruction():
    res = run_exact_dmd_wake_benchmark()
    assert res["st1_abs_err"] < 1e-12
    assert res["st2_abs_err"] < 1e-12
    assert res["reconstruction_rel_err"] < 1e-12
