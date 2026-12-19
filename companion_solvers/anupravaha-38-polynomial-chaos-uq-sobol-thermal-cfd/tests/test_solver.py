import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_pce_sobol_uq

def test_pce_matches_monte_carlo_and_sobol_bounds():
    res = run_pce_sobol_uq()
    assert res["std_vs_mc_rel_err"] < 0.005
    assert 0.98 < (res["sobol_S_k"] + res["sobol_S_h"]) <= 1.0
