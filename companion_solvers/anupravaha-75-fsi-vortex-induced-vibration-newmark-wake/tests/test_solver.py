import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_fsi_viv_benchmark

def test_viv_lockin_resonance_peak():
    res = run_fsi_viv_benchmark()
    assert res["lockin_gain_x"] > 5.0
    assert res["amp_lockin_Ur5_0"] > 2.5 * res["amp_Ur9_0"]
