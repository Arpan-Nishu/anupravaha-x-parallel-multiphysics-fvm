import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_koopman_dmdc_lqr_wake

def test_dmdc_id_and_wake_stabilization():
    res = run_koopman_dmdc_lqr_wake()
    assert res["dmdc_id_err"] < 1e-12
    assert res["open_loop_energy"] > 10.0
    assert res["wake_suppression_pct"] > 99.0
