import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_krylov_amg_benchmark

def test_amg_accelerates_pcg():
    res = run_krylov_amg_benchmark(32, 1e-9)
    assert res["amg_pcg_iters"] > 0
    assert res["amg_pcg_iters"] < 0.45 * res["jacobi_pcg_iters"]
    assert res["amg_rel_err"] < 1e-8
