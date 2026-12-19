import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_mrt_thermal_couette_brinkman

def test_mrt_couette_and_brinkman_heating():
    res = run_mrt_thermal_couette_brinkman()
    assert res["u_rel_l2"] < 0.02
    assert res["T_l2_err"] < 0.02
    assert res["T_max_num"] > 1.30
