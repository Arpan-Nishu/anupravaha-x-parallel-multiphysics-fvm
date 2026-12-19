import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_tbnn_equivariance_benchmark

def test_exact_so3_equivariance_and_closure():
    res = run_tbnn_equivariance_benchmark()
    assert res["so3_equivariance_err"] < 1e-14
    assert res["max_trace_err"] < 1e-15
    assert res["test_rel_err"] < 0.05
