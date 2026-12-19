import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_chebyshev_stability_spectrum

def test_spectral_eigenvalue_precision():
    res = run_chebyshev_stability_spectrum()
    assert res["max_4mode_rel_err"] < 1e-11
