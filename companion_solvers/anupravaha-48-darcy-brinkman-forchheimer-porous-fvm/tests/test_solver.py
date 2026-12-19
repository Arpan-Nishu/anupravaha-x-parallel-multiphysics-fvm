import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_dbf_benchmark

def test_darcy_brinkman_exact_and_forchheimer_drag():
    res = run_dbf_benchmark()
    assert res["brinkman_l2_err"] < 3e-4
    assert res["forchheimer_flux_attenuation_pct"] > 35.0
