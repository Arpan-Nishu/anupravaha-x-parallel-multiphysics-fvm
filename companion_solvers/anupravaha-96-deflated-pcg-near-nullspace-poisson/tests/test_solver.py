import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_deflated_pcg_multiphase

def test_deflated_pcg_accelerates_high_contrast():
    res = run_deflated_pcg_multiphase()
    assert res["speedup_x"] > 2.2
    assert res["deflated_true_rel_res"] < 1e-9
