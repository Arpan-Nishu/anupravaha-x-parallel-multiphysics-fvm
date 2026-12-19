import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_reynolds_bearing_fvm

def test_reynolds_load_capacity_exact():
    res = run_reynolds_bearing_fvm()
    assert res["load_rel_err"] < 1e-4
