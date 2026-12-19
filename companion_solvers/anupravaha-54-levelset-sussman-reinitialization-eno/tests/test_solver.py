import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_sussman_reinit

def test_eikonal_restoration_and_contour_conservation():
    res = run_sussman_reinit()
    assert res["eikonal_drop_x"] > 12.0
    assert res["zero_area_rel_drift"] < 0.02
