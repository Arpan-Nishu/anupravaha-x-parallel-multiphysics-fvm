import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import solve_mhd_hartmann_fvm

def test_hartmann_mhd_exact_agreement():
    for ha in [2.0, 10.0, 25.0]:
        r = solve_mhd_hartmann_fvm(160, ha)
        assert r["rel_l2_err"] < 1.5e-3
