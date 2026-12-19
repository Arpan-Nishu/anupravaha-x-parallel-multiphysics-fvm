import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_multifidelity_cokriging

def test_cokriging_beats_single_fidelity():
    res = run_multifidelity_cokriging()
    assert res["accuracy_gain_x"] > 8.0
