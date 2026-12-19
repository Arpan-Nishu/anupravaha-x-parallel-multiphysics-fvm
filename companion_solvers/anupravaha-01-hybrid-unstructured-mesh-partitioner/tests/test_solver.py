import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import build_and_partition_hybrid_mesh

def test_hybrid_gcl_and_rcb_balance():
    m = build_and_partition_hybrid_mesh(16, 16, 0.14, 4)
    assert m["num_tri"] > 0 and m["num_quad"] > 0
    assert abs(m["total_area"] - 1.0) < 1e-12
    assert m["max_gcl_error"] < 1e-14
    assert m["load_imbalance_pct"] <= 2.0
