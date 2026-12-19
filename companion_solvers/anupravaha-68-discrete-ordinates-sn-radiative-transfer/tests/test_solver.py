import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_sn_dom_radiation

def test_sn_flux_conservation_and_transmissivity():
    res = run_sn_dom_radiation()
    assert res["flux_divergence_rel_err"] < 1e-8
    assert 0.38 < res["dimensionless_heat_flux_psi"] < 0.45
