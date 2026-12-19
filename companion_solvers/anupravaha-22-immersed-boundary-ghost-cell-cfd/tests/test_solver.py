import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_ghost_cell_ibm_cylinder

def test_gc_ibm_accuracy():
    res = run_ghost_cell_ibm_cylinder()
    assert res["n_ghost_cells"] > 20
    assert res["fluid_l2_err"] < 0.015
