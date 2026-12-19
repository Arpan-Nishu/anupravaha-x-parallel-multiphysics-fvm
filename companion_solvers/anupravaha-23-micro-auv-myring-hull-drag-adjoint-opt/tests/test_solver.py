import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_micro_auv_optimization

def test_auv_hull_drag_reduction():
    res = run_micro_auv_optimization()
    assert 4.5 <= res["opt_L_over_D"] <= 7.8
    assert res["power_reduction_pct"] > 22.0
