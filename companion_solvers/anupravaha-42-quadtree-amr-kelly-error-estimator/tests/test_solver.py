import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_quadtree_amr_benchmark

def test_amr_compression_and_accuracy():
    res = run_quadtree_amr_benchmark()
    assert res["cell_compression_x"] > 3.2
    assert res["amr_l2_err"] < 0.25 * res["uniform_16_l2_err"]
    assert res["amr_l2_err"] < 1.35 * res["uniform_64_l2_err"]
