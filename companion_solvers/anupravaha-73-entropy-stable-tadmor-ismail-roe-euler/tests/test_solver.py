import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_entropy_conservative_vs_stable

def test_exact_ec_and_monotone_es():
    res = run_entropy_conservative_vs_stable()
    assert res["ec_entropy_drift"] < 1e-11
    assert res["entropy_violations"] == 0
    assert res["es_entropy_drop"] > 0.01
    assert res["mass_err"] < 1e-14
