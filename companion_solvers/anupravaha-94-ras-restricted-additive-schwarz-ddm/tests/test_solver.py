import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_ras_ddm_benchmark

def test_ras_accelerates_gmres():
    res = run_ras_ddm_benchmark()
    assert res["iter_speedup_x"] > 2.0
    assert res["final_rel_res"] < 1e-10
