import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_ergun_schumann_storage

def test_schumann_exact_enthalpy_conservation():
    res = run_ergun_schumann_storage()
    assert res["ergun_dP_Pa"] > 50.0
    assert res["Ts_inlet_K"] > 450.0
    assert res["energy_balance_rel_err"] < 1e-12
