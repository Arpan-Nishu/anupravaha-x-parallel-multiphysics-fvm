import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_powerlaw_channel_fvm

def test_powerlaw_cubic_profile():
    res = run_powerlaw_channel_fvm()
    assert res["rel_l2_err"] < 8e-4
