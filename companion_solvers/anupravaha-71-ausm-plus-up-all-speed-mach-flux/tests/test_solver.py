import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_ausm_all_speed_benchmark

def test_ausm_low_mach_coupling_and_supersonic_upwind():
    res = run_ausm_all_speed_benchmark()
    assert res["low_mach_mdot_response"] > 1e-3
    assert res["supersonic_upstream_leakage"] == 0.0
