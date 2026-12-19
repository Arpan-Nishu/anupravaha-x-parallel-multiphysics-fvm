import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_boiling_curve_benchmark

def test_zuber_chf_and_rohsenow_exponent():
    res = run_boiling_curve_benchmark()
    assert 1.05 < res["q_chf_MW_m2"] < 1.25
    assert abs(res["nucleate_log_slope"] - 3.0) < 1e-12
