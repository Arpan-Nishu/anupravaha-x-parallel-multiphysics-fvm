import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_meshgraphnet_unstructured_surrogate

def test_gnn_message_passing_accuracy():
    res = run_meshgraphnet_unstructured_surrogate()
    assert res["test_r2"] > 0.992
    assert res["test_rel_l2"] < 0.04
