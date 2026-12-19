import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_pemfc_gdl_solver

def test_pemfc_gdl_fvm_and_power():
    res = run_pemfc_gdl_solver()
    assert res["gdl_conc_rel_err"] < 1e-13
    assert res["max_power_W_cm2"] > 0.65
