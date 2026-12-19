import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_rcm_and_multicolor_benchmark

def test_rcm_bandwidth_compression_and_zero_color_conflicts():
    res = run_rcm_and_multicolor_benchmark(24, 24)
    assert res["compression_ratio"] > 8.0
    assert res["color_conflicts"] == 0
    assert res["num_colors"] <= 6
