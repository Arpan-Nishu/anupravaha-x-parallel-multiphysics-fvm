import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_conformal_cfd_uq

def test_finite_sample_conformal_coverage():
    res = run_conformal_cfd_uq()
    assert 0.875 <= res["empirical_coverage"] <= 0.945
