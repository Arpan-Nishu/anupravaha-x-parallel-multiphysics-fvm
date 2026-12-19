import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_spectral_fno2d_darcy_benchmark

def test_fno2d_spectral_operator_accuracy():
    res = run_spectral_fno2d_darcy_benchmark()
    assert res["test_r2"] > 0.998
    assert res["test_rel_l2"] < 0.015
