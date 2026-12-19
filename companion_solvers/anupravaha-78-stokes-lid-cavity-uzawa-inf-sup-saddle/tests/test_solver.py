import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_stokes_uzawa_cavity

def test_stokes_incompressibility_and_symmetry():
    res = run_stokes_uzawa_cavity()
    assert res["max_divergence"] < 1e-8
    assert res["stokes_symmetry_err"] < 1e-12
