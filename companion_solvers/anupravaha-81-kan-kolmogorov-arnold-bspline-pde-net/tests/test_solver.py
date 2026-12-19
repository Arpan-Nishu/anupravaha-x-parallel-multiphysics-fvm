import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_kan_bspline_pde

def test_kan_pde_accuracy():
    res = run_kan_bspline_pde()
    assert res["r2_score"] > 0.9999
    assert res["rel_l2_err"] < 2e-3
