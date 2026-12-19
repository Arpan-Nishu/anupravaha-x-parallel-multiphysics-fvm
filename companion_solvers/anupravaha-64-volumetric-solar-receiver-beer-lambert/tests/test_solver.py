import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from solver import run_volumetric_solar_receiver

def test_solar_receiver_energy_closure():
    res = run_volumetric_solar_receiver()
    assert res["Tf_outlet_K"] > 950.0
    assert res["energy_closure_rel_err"] < 1e-13
