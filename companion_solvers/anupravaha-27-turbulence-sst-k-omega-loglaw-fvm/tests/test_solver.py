import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_turbulent_channel_retau395

def test_viscous_sublayer_and_log_law():
    res = run_turbulent_channel_retau395()
    assert res["sublayer_rel_err"] < 0.04
    assert res["loglaw_rel_err"] < 0.035
