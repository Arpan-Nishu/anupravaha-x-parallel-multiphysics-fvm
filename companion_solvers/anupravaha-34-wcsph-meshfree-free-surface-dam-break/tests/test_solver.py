import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_wcsph_dam_break

def test_wcsph_surge_and_conservation():
    res = run_wcsph_dam_break()
    assert res["front_surge_gain_m"] > 0.05
    assert res["cm_y_drop_m"] > 0.02
    assert res["mass_err"] == 0.0
