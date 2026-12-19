import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_hydro_turbine_runner_panel

def test_hydrofoil_lift_and_euler_head():
    res = run_hydro_turbine_runner_panel()
    assert res["cl_rel_err"] < 0.01
    assert res["euler_runner_head_m"] > 10.0
