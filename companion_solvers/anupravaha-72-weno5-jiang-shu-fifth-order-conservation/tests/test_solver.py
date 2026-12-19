import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_weno5_benchmark

def test_fifth_order_weno5():
    res = run_weno5_benchmark()
    assert res["order_p"] > 4.85
    assert res["err_64"] < 2e-6
