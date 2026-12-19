import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_plic_vof_benchmark

def test_plic_exact_area_inversion():
    res = run_plic_vof_benchmark()
    assert res["max_volume_fraction_err"] < 1e-14
