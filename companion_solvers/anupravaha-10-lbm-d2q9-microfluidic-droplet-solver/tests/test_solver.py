import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_d2q9_shan_chen_droplet

def test_young_laplace_scaling_in_d2q9_lbm():
    r1 = run_d2q9_shan_chen_droplet(48, 10.0, 320)
    r2 = run_d2q9_shan_chen_droplet(56, 14.0, 320)
    assert r1["rho_liquid"] > 1.5 and r1["rho_vapor"] < 0.35
    assert r1["delta_p"] > r2["delta_p"] > 0.0
    assert abs(r1["sigma_est"] - r2["sigma_est"]) / r1["sigma_est"] < 0.15
