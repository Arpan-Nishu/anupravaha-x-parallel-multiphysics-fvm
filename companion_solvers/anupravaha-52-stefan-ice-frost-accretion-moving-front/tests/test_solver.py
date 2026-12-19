import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_stefan_front_benchmark

def test_stefan_front_accuracy():
    res = run_stefan_front_benchmark()
    assert res["front_rel_err"] < 0.005
