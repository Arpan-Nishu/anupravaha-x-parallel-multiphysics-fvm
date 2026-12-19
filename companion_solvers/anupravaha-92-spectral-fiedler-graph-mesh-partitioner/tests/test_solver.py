import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_spectral_fiedler_partitioner

def test_fiedler_finds_minimum_neck_cut():
    res = run_spectral_fiedler_partitioner()
    assert res["cuts_fiedler"] <= 4  # Exact 2-cell throat cut!
    assert res["cuts_fiedler"] < 0.20 * res["cuts_y_coord"]
    assert res["imbalance_cells"] == 0
