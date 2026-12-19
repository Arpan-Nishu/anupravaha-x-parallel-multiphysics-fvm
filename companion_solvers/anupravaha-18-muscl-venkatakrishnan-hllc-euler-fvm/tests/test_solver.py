import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_hllc_sod_benchmark

def test_hllc_venkatakrishnan_sod_accuracy():
    res = run_hllc_sod_benchmark(200, 0.20)
    assert res["rho_l1_err"] < 0.022
    assert 0.12 < res["rho_min"] and res["rho_max"] <= 1.001
