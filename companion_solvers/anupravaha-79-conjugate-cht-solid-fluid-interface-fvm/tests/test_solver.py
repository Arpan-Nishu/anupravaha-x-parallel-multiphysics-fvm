import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_cht_trilayer_fvm

def test_cht_exact_flux_continuity():
    res = run_cht_trilayer_fvm()
    assert res["flux_rel_err"] < 1e-9
    assert res["in_out_jump"] / res["q_exact_W_m2"] < 1e-9
