import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_esp_diffuser_baffle_optimization

def test_esp_icac_uniformity_and_efficiency():
    res = run_esp_diffuser_baffle_optimization()
    assert res["cv_unbaffled"] > 0.45
    assert res["cv_baffled"] < 0.15  # ICAC EP-7 standard threshold
    assert res["eta_baffled"] > res["eta_unbaffled"] + 0.03
    assert res["ash_slip_reduction_pct"] > 50.0
