import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_prism_layer_inflator

def test_prism_inflation_valid_and_yplus():
    res = run_prism_layer_inflator()
    assert 0.7 < res["first_layer_y_plus"] <= 1.0
    assert res["min_cell_area_m2"] > 0.0
