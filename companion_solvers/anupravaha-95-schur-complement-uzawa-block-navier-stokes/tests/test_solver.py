import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_block_schur_oseen

def test_schur_preconditioner_collapse():
    res = run_block_schur_oseen()
    assert res["iters_block_schur"] <= 20
    assert res["speedup_x"] > 3.5
    assert res["rel_res"] < 1e-10
