import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_bingham_plug_fvm

def test_bingham_rigid_plug_accuracy():
    res = run_bingham_plug_fvm()
    assert res["rel_l2_err"] < 0.003
