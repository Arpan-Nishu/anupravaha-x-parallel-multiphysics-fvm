import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_ewod_benchmark

def test_ewod_contact_angle_and_volume():
    res = run_ewod_benchmark()
    assert res["theta_actuated_deg"] < 75.0
    assert res["radius_expansion_pct"] > 30.0
    assert res["volume_rel_err"] < 1e-14
