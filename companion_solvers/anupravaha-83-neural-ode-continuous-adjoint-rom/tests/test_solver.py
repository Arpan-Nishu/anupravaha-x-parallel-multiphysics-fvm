import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_neural_ode_adjoint_check

def test_continuous_adjoint_gradient_accuracy():
    res = run_neural_ode_adjoint_check()
    assert res["adjoint_vs_fd_rel_err"] < 1e-5
