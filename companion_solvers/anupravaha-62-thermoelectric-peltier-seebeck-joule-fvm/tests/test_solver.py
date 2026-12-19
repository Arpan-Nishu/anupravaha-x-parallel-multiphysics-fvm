import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_thermoelectric_fvm

def test_peltier_max_cooling_delta_T():
    res = run_thermoelectric_fvm()
    assert res["dT_max_fvm_K"] > 60.0
    assert res["rel_err"] < 1e-4
