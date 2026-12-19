import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_sem_benchmark

def test_exponential_spectral_element_accuracy():
    res = run_sem_benchmark()
    assert res["err_N10"] < 1e-10
    assert res["spectral_gain_x"] > 1e6
