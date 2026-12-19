import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_clsvof_curvature_and_vortex_reversal

def test_clsvof_curvature_and_mass_conservation():
    res = run_clsvof_curvature_and_vortex_reversal(64, 0.20)
    assert res["curvature_rel_err"] < 0.02
    assert res["mass_conservation_err"] < 1e-13
    assert res["shape_l1_err"] < 0.03
