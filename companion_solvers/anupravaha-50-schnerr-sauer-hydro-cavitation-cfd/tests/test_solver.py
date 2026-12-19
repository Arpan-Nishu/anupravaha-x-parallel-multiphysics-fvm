import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_cavitation_benchmark

def test_cavitation_inception_and_collapse():
    res = run_cavitation_benchmark()
    assert res["max_alpha_noncav"] < 1e-4
    assert res["max_alpha_cavitating"] > 0.25
    assert res["outlet_alpha_collapsed"] < 0.01
