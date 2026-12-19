import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_rayleigh_plesset_collapse

def test_exact_rayleigh_collapse_time():
    res = run_rayleigh_plesset_collapse()
    assert res["collapse_time_rel_err"] < 0.002
