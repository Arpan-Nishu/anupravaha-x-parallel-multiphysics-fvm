import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_electroosmotic_edl_fvm

def test_helmholtz_smoluchowski_plug_flow():
    res = run_electroosmotic_edl_fvm()
    assert res["psi_l2_err"] < 5e-4
    assert res["u_eof_l2_err"] < 5e-4
    assert abs(res["u_center_over_uHS"] - 1.0) < 1e-3
