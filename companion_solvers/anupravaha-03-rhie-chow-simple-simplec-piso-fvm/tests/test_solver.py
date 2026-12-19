import sys, os, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_kovasznay_projection_benchmark

def test_kovasznay_second_order_navier_stokes():
    r32 = run_kovasznay_projection_benchmark(32)
    r64 = run_kovasznay_projection_benchmark(64)
    order = np.log(r32["momentum_fvm_l2"] / r64["momentum_fvm_l2"]) / np.log(2.0)
    assert 1.95 <= order <= 2.08
    assert r64["div_l2"] < 5e-3
