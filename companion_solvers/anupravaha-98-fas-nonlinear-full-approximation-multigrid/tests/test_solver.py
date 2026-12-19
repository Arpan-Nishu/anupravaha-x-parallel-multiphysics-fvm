import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_fas_nonlinear_multigrid

def test_fas_rapid_nonlinear_convergence():
    res = run_fas_nonlinear_multigrid()
    assert res["res_fas_12cycles"] < 1e-9
    assert res["residual_gain_x"] > 1e6
    assert res["max_sol_err"] < 2e-3
