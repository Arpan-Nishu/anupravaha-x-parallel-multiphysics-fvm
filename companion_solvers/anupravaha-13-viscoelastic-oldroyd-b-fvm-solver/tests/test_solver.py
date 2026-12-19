import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import solve_oldroyd_b_planar_poiseuille

def test_oldroyd_b_velocity_and_normal_stress():
    res = solve_oldroyd_b_planar_poiseuille(64, 0.4, 1.2, 200)
    assert res["u_rel_l2"] < 1e-4
    assert res["txx_rel_l2"] < 1e-3
