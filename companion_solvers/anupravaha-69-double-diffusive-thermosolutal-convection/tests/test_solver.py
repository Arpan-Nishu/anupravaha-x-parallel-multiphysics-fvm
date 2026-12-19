import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_thermosolutal_benchmark

def test_aiding_and_opposing_buoyancy():
    res = run_thermosolutal_benchmark()
    assert abs(res["vmax_aiding"] / res["vmax_pure_thermal"] - 2.0) < 1e-12
    assert res["vmax_opposing_cancel"] < 1e-14
    assert res["max_fvm_err"] < 1e-4
