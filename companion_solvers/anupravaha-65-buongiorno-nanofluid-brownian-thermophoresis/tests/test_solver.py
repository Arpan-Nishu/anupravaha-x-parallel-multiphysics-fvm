import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_buongiorno_nanofluid_fvm

def test_nanofluid_thermophoresis_and_conservation():
    res = run_buongiorno_nanofluid_fvm()
    assert res["phi_cold_wall"] > 2.5 * res["phi_hot_wall"]
    assert res["profile_rel_l2"] < 5e-4
    assert res["mass_rel_err"] < 1e-11
