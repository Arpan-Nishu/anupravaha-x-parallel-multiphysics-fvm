import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_dg_p2_convergence

def test_third_order_dg_p2():
    res = run_dg_p2_convergence()
    assert res["order_p"] > 2.95
    assert res["err_64"] < 2e-5
