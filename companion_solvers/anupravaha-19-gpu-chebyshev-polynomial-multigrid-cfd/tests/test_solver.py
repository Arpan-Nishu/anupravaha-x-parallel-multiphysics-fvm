import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_chebyshev_multigrid_vs_jacobi_benchmark

def test_chebyshev_smoother_beats_damped_jacobi():
    res = run_chebyshev_multigrid_vs_jacobi_benchmark(40, 1e-10)
    assert res["chebyshev_vcycles"] < res["jacobi_vcycles"]
    assert res["global_allreduces_per_step"] == 0
