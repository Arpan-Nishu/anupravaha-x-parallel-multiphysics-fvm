import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_lucas_washburn_benchmark

def test_washburn_diffusion_and_jurin_height():
    res = run_lucas_washburn_benchmark()
    assert res["r2_early_washburn"] > 0.9995
    assert res["eq_rel_err"] < 0.002
