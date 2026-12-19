import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import evaluate_taylor_ehd_regime_map

def test_taylor_ehd_circulation_and_deformation_signs():
    rows = {r["regime"]: r for r in evaluate_taylor_ehd_regime_map()}
    assert rows["Prolate"]["deformation_Ca0p2"] > 0.0
    assert rows["Oblate"]["deformation_Ca0p2"] < 0.0
    assert abs(rows["Zero_Circulation"]["tangential_vel_theta45"]) < 1e-14
