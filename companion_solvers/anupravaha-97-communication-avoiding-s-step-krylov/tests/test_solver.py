import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_ca_s_step_cg

def test_s_step_cuts_global_synchronizations():
    res = run_ca_s_step_cg()
    assert res["sync_reduction_x"] > 4.0
    assert res["rel_res"] < 1e-11
    assert res["sol_diff_vs_cg"] < 1e-10
