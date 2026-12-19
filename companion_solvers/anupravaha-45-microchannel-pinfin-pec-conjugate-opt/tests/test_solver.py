import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_pinfin_pec_optimization

def test_pec_exceeds_unity_and_cuts_thermal_resistance():
    res = run_pinfin_pec_optimization()
    assert res["max_PEC"] > 1.35
    assert res["Rth_reduction_pct"] > 35.0
