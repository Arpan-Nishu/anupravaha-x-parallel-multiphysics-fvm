import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_taylor_couette_fvm

def test_taylor_couette_exact_profile():
    res = run_taylor_couette_fvm()
    assert res["rel_l2_err"] < 2e-4
