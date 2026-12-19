import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_gp_ei_mixer_opt

def test_bayesian_opt_reaches_global_optimum():
    res = run_gp_ei_mixer_opt()
    assert res["optimality_ratio"] > 0.985
