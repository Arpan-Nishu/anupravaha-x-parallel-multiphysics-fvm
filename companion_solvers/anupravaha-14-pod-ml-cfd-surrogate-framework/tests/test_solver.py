import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_pod_ml_cfd_surrogate_benchmark

def test_pod_ml_surrogate_high_accuracy():
    res = run_pod_ml_cfd_surrogate_benchmark()
    assert res["captured_energy_pct"] > 99.9
    assert res["test_r2"] > 0.995
    assert res["test_rel_l2"] < 0.015
