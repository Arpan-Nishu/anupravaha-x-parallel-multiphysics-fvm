import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_cutcell_small_cell_benchmark

def test_cutcell_stability_and_conservation():
    res = run_cutcell_small_cell_benchmark()
    assert res["unmerged_max_amp"] > 1e12
    assert 1.0 < res["merged_max_amp"] <= 1.41
    assert res["mass_conservation_err"] < 1e-14
