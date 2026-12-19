import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import solve_p1_coupled_radiation_conduction

def test_p1_marshak_analytical_flux_and_nonlinear_temperature():
    res = solve_p1_coupled_radiation_conduction(80, 2.0, 0.10)
    assert res["rad_eq_rel_err"] < 1e-10
    # Radiation bows temperature above pure linear conduction midpoint 750 K
    assert res["coupled_mid_T_K"] > 770.0
