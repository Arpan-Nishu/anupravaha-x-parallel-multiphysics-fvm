import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_delaunay_benchmark

def test_empty_circumcircle_and_exact_area():
    res = run_delaunay_benchmark()
    assert res["n_triangles"] > 100
    assert res["area_err"] < 1e-13
    assert res["delaunay_violations"] == 0
