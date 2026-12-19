import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_ale_dgcl_benchmark

def test_dgcl_freestream_preservation():
    res = run_ale_dgcl_benchmark()
    assert res["dgcl_freestream_err"] < 1e-14
    assert res["naive_freestream_err"] > 0.02
