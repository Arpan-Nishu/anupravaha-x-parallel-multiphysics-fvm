import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_low_mach_precond_benchmark

def test_turkel_condition_collapse():
    res = run_low_mach_precond_benchmark()
    assert res["cond_unpreconditioned"] > 900.0
    assert abs(res["cond_turkel_preconditioned"] - 2.618034) < 0.01
    assert res["stiffness_reduction_x"] > 350.0
    assert res["non_boussinesq_mass_err"] < 1e-14
