import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_parareal_pde_benchmark

def test_parareal_rapid_convergence():
    res = run_parareal_pde_benchmark()
    assert res["err_coarse_k0"] > 1e-3
    assert res["err_parareal_k4"] < 1e-9
