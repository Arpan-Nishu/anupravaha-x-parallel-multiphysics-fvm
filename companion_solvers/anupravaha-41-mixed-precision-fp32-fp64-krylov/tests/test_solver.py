import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_mixed_precision_poisson

def test_mixed_precision_reaches_fp64_floor():
    res = run_mixed_precision_poisson()
    assert res["rel_res_pure_fp32"] > 1e-8  # Stalls at IEEE-754 FP32 unit roundoff ~6e-8
    assert res["rel_res_mixed_fp32_fp64"] < 1e-14
    assert res["precision_gain_x"] > 1e8
