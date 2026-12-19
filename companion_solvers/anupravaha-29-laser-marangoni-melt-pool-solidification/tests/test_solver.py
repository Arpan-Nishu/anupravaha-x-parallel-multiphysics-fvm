import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_laser_marangoni_benchmark

def test_marangoni_pool_reversal():
    res = run_laser_marangoni_benchmark()
    # Negative dsigma/dT drives outward flow (u > 0 on right of beam) & wider/shallower pool; positive reverses inward & deepens!
    assert res["u_surf_right_neg"] > 0.0
    assert res["u_surf_right_pos"] < 0.0
    assert res["depth_gamma_pos"] > res["depth_gamma_neg"]
