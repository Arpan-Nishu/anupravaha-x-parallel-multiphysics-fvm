import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_sofc_channel_fvm

def test_sofc_conservation_and_nernst_depletion():
    res = run_sofc_channel_fvm()
    assert res["molar_conservation_err"] < 1e-15
    assert res["E_in_V"] > res["E_out_V"] + 0.08
    assert res["T_rise_K"] > 10.0
