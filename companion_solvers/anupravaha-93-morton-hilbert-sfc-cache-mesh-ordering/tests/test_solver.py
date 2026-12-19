import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_morton_sfc_3d_benchmark

def test_morton_3d_stride_reduction():
    res = run_morton_sfc_3d_benchmark()
    assert res["stride_compression_x"] > 12.0
