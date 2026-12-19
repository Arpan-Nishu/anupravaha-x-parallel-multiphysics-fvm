import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_dep_crossover_benchmark

def test_dep_exact_crossover_and_sign_reversal():
    res = run_dep_crossover_benchmark()
    assert res["abs_re_cm_at_xo"] < 1e-15
    assert res["re_cm_low_freq"] < -0.10
    assert res["re_cm_high_freq"] > 0.10
