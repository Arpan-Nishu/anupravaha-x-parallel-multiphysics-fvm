import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_sindy_burgers_discovery

def test_sindy_exact_sparsity_and_coefficients():
    res = run_sindy_burgers_discovery()
    assert res["discovered_nnz"] == 2
    assert res["adv_abs_err"] < 2e-3
    assert res["visc_rel_err"] < 5e-3
