import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_coupled_mh_benchmark

def test_mh_thermal_coupling_boost_and_mass_conservation():
    res = run_coupled_mh_benchmark()
    assert res["transfer_boost_pct"] > 30.0
    assert res["mass_conservation_err_kg"] < 1e-13
