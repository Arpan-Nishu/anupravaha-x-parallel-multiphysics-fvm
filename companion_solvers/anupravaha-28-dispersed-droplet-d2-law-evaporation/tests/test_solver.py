import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_d2_law_benchmark

def test_d2_linearity_and_convective_acceleration():
    res = run_d2_law_benchmark()
    assert res["r2_quiescent_d2"] > 0.99999
    assert res["k_evap_rel_err"] < 1e-10
    assert res["conv_accel_pct"] > 45.0
