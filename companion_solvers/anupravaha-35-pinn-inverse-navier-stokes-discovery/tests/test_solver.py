import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_pinn_inverse_taylor_green

def test_inverse_viscosity_and_hidden_pressure():
    res = run_pinn_inverse_taylor_green()
    assert res["nu_rel_err"] < 0.01
    assert res["hidden_pressure_r2"] > 0.998
