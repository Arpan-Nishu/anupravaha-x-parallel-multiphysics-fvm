import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_deeponet_benchmark

def test_deeponet_operator_accuracy():
    res = run_deeponet_benchmark()
    assert res["test_r2"] > 0.9995
    assert res["test_rel_l2"] < 0.015
