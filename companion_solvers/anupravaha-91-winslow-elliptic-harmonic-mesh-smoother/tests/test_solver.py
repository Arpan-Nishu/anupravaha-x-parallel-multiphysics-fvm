import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_winslow_untangler

def test_winslow_eliminates_all_inverted_cells():
    res = run_winslow_untangler()
    assert res["inverted_before"] >= 5
    assert res["inverted_after"] == 0
    assert res["min_jac_normalized"] > 0.85
