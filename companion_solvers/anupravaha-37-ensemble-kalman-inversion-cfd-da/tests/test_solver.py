import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_eki_thermal_assimilation

def test_eki_parameter_recovery():
    res = run_eki_thermal_assimilation()
    assert res["err_posterior_rel"] < 0.025
    assert res["error_drop_x"] > 12.0
