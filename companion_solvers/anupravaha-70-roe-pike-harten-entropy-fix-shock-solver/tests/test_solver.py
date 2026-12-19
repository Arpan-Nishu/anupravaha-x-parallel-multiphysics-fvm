import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_roe_sod

def test_roe_positivity_and_conservation():
    res = run_roe_sod()
    assert 0.124 <= res["min_rho"] <= 0.126
    assert 0.999 <= res["max_rho"] <= 1.001
    assert 0.35 < res["mid_rho"] < 0.48
    assert res["mass_err"] < 1e-13
