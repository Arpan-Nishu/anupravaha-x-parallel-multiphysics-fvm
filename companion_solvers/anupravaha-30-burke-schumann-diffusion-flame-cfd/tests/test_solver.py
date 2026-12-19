import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_burke_schumann_flame

def test_flame_height_and_mixture_fraction():
    res = run_burke_schumann_flame()
    assert res["height_rel_err"] < 0.02
    assert res["midplane_l2_err"] < 0.005
