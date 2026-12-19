import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_adjoint_verification_and_topology_opt

def test_discrete_adjoint_exact_gradient_and_optimization():
    res = run_adjoint_verification_and_topology_opt()
    assert res["adjoint_vs_complex_step_rel_err"] < 1e-13
    assert res["reduction_pct"] > 50.0
